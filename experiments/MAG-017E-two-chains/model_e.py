"""Secants in a five-dimensional material/angle chart. No adjoint or reused old-field slope."""
from paths_e import *
from metrics_e import metrics
from stability_step import propose
from helpers.chain_metrics import repair_progress
from selection_e import target
KEYS=['tilt','upright','side_exc','side_slide','impact_peak','impact_rise','loaded_transfer','flight',
      'prolonged_unloading','mean_support','net','steady']
K=len(KEYS)
def hard(v):
    return np.array([v['raw'][k] for k in KEYS],float)
def soft(v):
    wide={'tilt':1201,'upright':1201,'side_exc':901,'impact_peak':901,'impact_rise':901,'loaded_transfer':901,'prolonged_unloading':901,'flight':901}
    return np.array([v['soft'][k]+np.log(wide.get(k,1))/120 for k in KEYS])
def values(v):
    return np.r_[v['D'],hard(v),soft(v)]
def domain(v,line):
    if v['route']=='HOLD':raise ValueError('hold')
    if not v['eligible']:return 'repair'
    if line['purpose']=='prevention':return 'prevention'
    return 'advance'
def scale(v,line):
    # Fixed index set throughout prediction/validation of one step.
    return [KEYS.index(k) for k in v['active']] if not v['eligible'] else [KEYS.index(line['focus'])]
def objective(y,mode,index):
    if mode=='advance':return float(y[0])
    q=y[1+K:][index]
    if mode=='prevention':return -float(q[0])
    return -float(np.max(q,initial=0.))
def raw_obj(y,mode,index):
    if mode=='advance':return float(y[0])
    a=y[1:1+K][index]
    return -float(a[0] if mode=='prevention' else np.max(a,initial=0.))
def error_stats(ref,rep):
    assert ref['key']==rep['key'] and ref['sha_table']==rep['sha_table'] and ref['name']!=rep['name']
    assert ref['log_sha']!=rep['log_sha'] and len(ref['name'])>2
    assert ref['fixture_id']==rep['fixture_id'] and ref['policy_id']==rep['policy_id']
    assert ref['route']!='HOLD' and rep['route']!='HOLD'
    return dict(reference=ref['name'],confirmation=rep['name'],max_abs_D=abs(ref['D']-rep['D']),
                abs_delta=np.abs(values(ref)-values(rep)),peak_shift_ms=rep['peak_ms']-ref['peak_ms'],
                exact_route=ref['route']==rep['route'] and set(ref['active'])==set(rep['active']))
def get_table(name):
    with np.load(get_run(name)/'audit_mesh.npz',allow_pickle=False) as z:tb=z['tb'][:,:9].copy()
    return tb
def steps(v,probes):
    # Each observation is a one-sided difference relative to the original parent.
    data=[];out=[];tb=[];indices=[];ref=get_table(v['name'])
    for name in probes:
        if not name:continue
        r=load_json(S/'plans'/(name+'.json'))
        obs=metrics(name)
        if obs['route']=='HOLD':continue
        assert r['role']=='probe' and r['parent']==v['name']
        x=np.array(r['coords']);k=int(np.argmax(abs(x)))
        assert abs(x[k])>.002 and np.linalg.norm(np.delete(x,k))<1.e-7 and k not in indices
        indices.append(k)
        data.append(x[k]);out.append((values(obs)-values(v))/x[k])
        if k<3:tb.append(((get_table(name)-ref)/x[k]).ravel())
    assert len(indices)>0
    mat=np.stack(tb,axis=1) if tb else np.empty((ref.size,0))
    if tb:
        assert np.linalg.matrix_rank(mat)==len(tb) and np.linalg.cond(mat)<1e7
    return dict(base=v['name'],indices=indices,norms=data,G=np.array(out).T,
               maps=mat,shape_axes=[ix for ix in indices if ix<3],probes=probes)
def coordinates(model,pre,post,x):
    idx=model['indices'];A=model['maps']
    b=(post[:,:9]-pre[:,:9]).ravel()
    co=np.array(x)[idx].copy()
    outside=0.
    if A.shape[1]:
        z=np.linalg.lstsq(A,b,rcond=1e-10)[0]
        for k,t in zip(model['shape_axes'],z):co[idx.index(k)]=t
        outside=np.linalg.norm(b-A@z)/max(1e-14,np.linalg.norm(b))
    elif np.linalg.norm(b)>1.e-10:raise ValueError('novel shape without response direction')
    return co,float(outside)
def refresh(model,parent,child,plan):
    x=np.array(plan['analysis']['projected'])
    assert plan['parent']==parent['name'] and plan['name']==child['name'] and plan['role']=='trial'
    actual=values(child)-values(parent)
    G=model['G'];old=G@x
    if x@x<=1.e-12:raise ValueError('empty response coordinate')
    # Minimum-change secant through the latest accepted pair.
    model['G']=G+np.outer(actual-old,x)/(x@x)
    np.testing.assert_allclose(model['G']@x,actual,atol=1.e-8,rtol=0)
    return model
def limits(v,line,model):
    G=model['G'];g=G[0];H=G[1:1+K];h=G[1+K:];c=hard(v)
    idx=scale(v,line);mode=domain(v,line)
    if mode=='advance':
        # If the S chain has repaired a violation, preserve a measured safety buffer.
        if line.get('protect_raw'):
            for key,limit in line['protect_raw'].items():c[KEYS.index(key)]-=limit
        return g,H,c
    if mode=='prevention':
        i=idx[0];charge=-h[i]
        # Guard the raw priority metric and preserve the complete initial forward floor.
        rows=np.vstack([H,H[i],-g])
        val=np.r_[c,0.,line['bottom']/6-v['D']]
        if line['focus']!='tilt':
            # Prevent material growth in roll, allowing numerical resolution.
            rows=np.vstack([rows,H[0]]);val=np.r_[val,-max(.001,abs(c[0]+1)*.02)]
        return charge,rows,val
    # Minimax first on smooth violations, subject to no worsening of raw rows.
    # Additional active hard constraints start at zero, so their linear change must be <=0.
    rows=np.vstack([H,h[idx]])
    rhs=np.r_[np.minimum(c,0.),np.maximum(soft(v)[idx],1.e-10)]
    if line.get('joint'):
        # Still reversing. Minimize the worst real performance violation under
        # strict preventive descent. A conical interior avoids near-zero gains
        # from optimizing right on the intersection of both linear constraints.
        j=KEYS.index(line['focus'])
        improve=g/max(np.linalg.norm(g),1.e-12)
        risk=h[j]/max(np.linalg.norm(h[j]),1.e-12)
        raw=H[j]/max(np.linalg.norm(H[j]),1.e-12)
        rows=np.vstack([rows,risk+.20*improve,raw+.20*improve,-improve-.20*risk,H[0]])
        rhs=np.r_[rhs,0.,0.,0.,max(.001,abs(c[0]+1)*.02)]
    return g,rows,rhs
def direction(v,line,model,radius,pure=False,subset=None):
    g,H,c=limits(v,line,model)
    take=np.arange(len(g)) if subset is None else np.asarray(subset,int)
    if pure:
        g=model['G'][0];H=np.empty((0,len(g)));c=np.empty(0)
    # A unit-ball reparameterization leaves the hard inequalities unchanged.
    unit=radius if radius>2 else 1.
    res=propose(g[take]*unit,H[:,take]*unit,c,radius/unit)
    if res['status']!='proposal':return None,res
    if unit!=1.:
        res['step']=(np.asarray(res['step'])*unit).tolist()
        res['radius']=float(np.linalg.norm(res['step']))
        res['ball_rescale']=unit
    x=np.zeros(5)
    for j,z in zip(take,res['step']):x[model['indices'][j]]=z
    return x,res
def assess_prediction(v,line,model,corrected,repeat=None):
    mode=domain(v,line);index=scale(v,line)
    start=values(v);G=model['G'];x=np.asarray(corrected['x'])
    on_surface=x[model['indices']]
    projected,miss=coordinates(model,get_table(v['name']),corrected['table'],x)
    predicted=start+G@projected
    surf=start+G@on_surface
    gain=objective(predicted,mode,index)-objective(start,mode,index)
    raw_gain=raw_obj(predicted,mode,index)-raw_obj(start,mode,index)
    em=abs(objective(surf,mode,index)-objective(predicted,mode,index))
    ep=abs((surf-predicted)[0])
    g,H,c=limits(v,line,model)
    guard=c+H@projected-np.maximum(c,0.)
    if mode=='repair' and line.get('joint'):
        # The cone regularizes the proposal only. Check both original risk rows
        # and actual recovery directly at the remapped design.
        i=KEYS.index(line['focus'])
        guard=np.r_[guard[:-4],predicted[i+1]-start[i+1],predicted[i+K+1]-start[i+K+1],
                       start[0]-predicted[0],guard[-1]]
    allowed=bool(np.max(guard,initial=0.)<=1.e-7)
    if mode=='repair':
        # Never trade one hard violation for another through a smoothed proxy.
        allowed=allowed and bool(np.max(predicted[1:1+K]-np.maximum(hard(v),0.))<=1.e-7)
    prediction=dict(mode=mode,focus=line['focus'],targets=[KEYS[i] for i in index],
        index=index,projected=projected,geometric=on_surface,unrepresented_table_fraction=miss,
        predicted_D=float(predicted[0]),predicted_S6=6*predicted[0],predicted_delta_D=predicted[0]-v['D'],
        by_coordinate_D=(G[0]*projected),predicted_constraints=dict(zip(KEYS,predicted[1:1+K])),
        signed_guard_residual=guard,protected=allowed,prediction=gain,predicted_raw_drop=raw_gain,
        current_scalar=objective(start,mode,index),map_error=em,map_error_D=ep,
        units='mm/turn' if mode=='advance' else 'dimensionless',prediction_vector=predicted)
    if repeat is not None:
        assert repeat['exact_route']
        re=np.array(repeat['abs_delta'])
        er=float(re[0] if mode=='advance' else max(re[1+K:][index]))
        eps=max(.003 if mode=='advance' else 1e-5,5*er,2*em)
        prediction.update(repeat_error=er,eps=eps,repeat_case=repeat['confirmation'],epsilon_D=max(.003,5*re[0],2*ep))
        if mode=='repair' and line.get('joint'):
            i=KEYS.index(line['focus']);j=i+1+K
            dr=start[j]-predicted[j]
            margin=max(1.e-5,5*re[j],2*abs(predicted[j]-surf[j]))
            prediction.update(prevent_drop=dr,prevent_error=margin,
                 protected=allowed and dr>margin and predicted[1+i]<start[1+i] and predicted[0]>start[0])
    return prediction
def mark(parent,child,plan,line):
    pre=plan['analysis'];mode=pre['mode']
    result=dict(child=child['name'],parent=parent['name'],purpose=mode,eligible=child['eligible'],route=child['route'],
                predicted=pre['prediction'],eps=pre['eps'],rho=None,accepted=False,decision_time=now(),issues=[])
    if child['route']=='HOLD':
        result['issues'].append('invalid_model')
        result['next_radius']=line['radius'];return result
    index=pre['index'];before=values(parent);after=values(child)
    observed=objective(after,mode,index)-objective(before,mode,index)
    rawgain=raw_obj(after,mode,index)-raw_obj(before,mode,index)
    assert pre['prediction']>pre['eps'] and pre['protected']
    rho=observed/pre['prediction']
    errs=[]
    if observed<=pre['eps']:errs.append('small_or_negative_gain')
    if line.get('root')=='H0' and line.get('protocol_change'):
        if min(child['D']-parent['D'],pre['predicted_delta_D'])<=pre['epsilon_D']:errs.append('H0_D_resolution')
    if rho<.10:errs.append('rho')
    if mode=='advance':
        if not (parent['eligible'] and child['eligible']):errs.append('qualification')
        for key,top in line.get('protect_raw',{}).items():
            if child['raw'][key]>top+1e-7:errs.append('lost_repair_margin_'+key)
    elif mode=='prevention':
        if not (parent['eligible'] and child['eligible']):errs.append('qualification')
        if child['S6_mm']<line['bottom']:errs.append('forward_floor')
        if rawgain<=0.:errs.append('raw_risk')
        if line['focus']!='tilt' and child['roll_deg']>parent['roll_deg']+max(.012,.02*parent['roll_deg']):errs.append('tilt_worse')
    else:
        old=set(parent['active']);new=set(child['active'])
        prior={k:max(1.e-15,parent['raw'][k]) for k in old}
        posterior={k:max(1.e-15,child['raw'][k]) if k in new else 0. for k in old}
        diagnosis=repair_progress(old,new,prior,posterior)
        if not diagnosis['progress'] or rawgain<=0.:errs.append('no_raw_repair')
        result['raw_progress']=diagnosis
        if child['zero_n']>parent['zero_n'] or child['worst_weak_ms'] is None:errs.append('support_guard')
        if 'prolonged_unloading' in old and child['longest_weak_ms']>parent['longest_weak_ms']:errs.append('weak_interval')
        if 'tilt' in old and child['over_tilt_ms']>parent['over_tilt_ms']:errs.append('tilt_duration')
        if line.get('joint'):
            k=line['focus'];extra=parent['soft'][k]-child['soft'][k]
            result.update(prevent_metric=k,prevent_measured=extra,prevent_rho=extra/pre['prevent_drop'],
                        prevent_raw=parent['raw'][k]-child['raw'][k])
            if extra<=pre['prevent_error'] or result['prevent_rho']<.1 or result['prevent_raw']<=0:
                errs.append('no_preventive_progress')
            if child['S6_mm']<=max(line['bottom'],parent['S6_mm']):errs.append('recovery_floor')
            if k!='tilt' and child['roll_deg']>parent['roll_deg']+max(.012,.02*parent['roll_deg']):errs.append('tilt_worse')
    if rho<0.:
        result['opposite']=dict(check='compare physical map and dominant contact windows before another proposal',
                     peak_parent=parent['peak_ms'],peak_child=child['peak_ms'],roll_parent=parent['roll_at'],
                     roll_child=child['roll_at'],rise_parent=parent['rise_end_ms'],rise_child=child['rise_end_ms'])
    close_to_guard=any(max(parent['raw'][k],child['raw'][k])>-.25 for k in KEYS if k not in ('net','steady'))
    size=plan['actual_radius'];R0=line['radius']
    conservative=min(rho,result.get('prevent_rho',rho))
    new_radius=.5*R0 if errs or conservative<.4 else (min(line.get('max_radius',2.),1.5*R0) if conservative>.75 and size>=.8*R0 and not close_to_guard else R0)
    result.update(observed=observed,raw_improvement=rawgain,rho=rho,issues=errs,accepted=not errs,
        actual_D_change=child['D']-parent['D'],actual_S6_change=child['S6_mm']-parent['S6_mm'],
        prediction_error=observed-pre['prediction'],radius=R0,used_norm=size,
        next_radius=new_radius,hard_boundary_near=close_to_guard,
        parent_S6=parent['S6_mm'],child_S6=child['S6_mm'],child_failed=child['failed'])
    return result
