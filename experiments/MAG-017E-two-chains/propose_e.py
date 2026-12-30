"""Prospective proposals and independent measured decisions. Never dispatch a solver here."""
from paths_e import *
from basis_e import m,Chart,basis_for,repaired
from design_e import register,from_exact,make_key
from metrics_e import metrics
from model_e import KEYS,values,hard,soft,scale,domain,error_stats,steps,refresh,direction,assess_prediction,mark
from selection_e import target
from helpers.chain_metrics import effects
from functools import lru_cache

def chain_file(ch):return S/'lineage'/(ch+'.json')
def get_line(ch):return load_json(chain_file(ch))
def initial(ch,root):
    sel=load_json(S/'selection.json')
    v=metrics(root)
    goal='advance' if ch=='P' and v['eligible'] else target(v)
    mode='prevention' if ch=='S' and v['eligible'] else ('advance' if v['eligible'] else 'repair')
    joint=ch=='S' and sel['S_mode']=='repair_with_prevention'
    if joint:goal=sel['focus']
    return dict(chain=ch,root=root,focus=sel['focus'] if joint else target(v),purpose=mode,goal=goal,
          joint=joint,bottom=sel['protect_S6_mm'] if ch=='S' else None,chosen=sel['sealed'],
          parent=root,radius=1.,baseline=root if v['eligible'] else None,
          probes=[],accepted=[],trials=[],failed_directions=[],probe_axes=[],skip=[],controls={},
          repeat=None,check=None,pause=None,finished=False,history=[])
def ensure_lines():
    sel=load_json(S/'selection.json')
    for ch in ('P','S'):
        if not chain_file(ch).exists():
            dump(chain_file(ch),initial(ch,sel[ch]),True)
def plan_for(name):return load_json(S/'plans'/(name+'.json'))
def next_name(line):
    ch=line['chain'];old=[int(p.stem[-3:]) for p in (S/'plans').glob(line['root'][0]+'_'+ch+'_*.json')]
    return '%s_%s_%03d'%(line['root'][0],ch,1+max(old,default=0))
def param_at(line,name):
    d,a,r=m.restore(name)
    raw=basis_for(line['root'],line['goal'])
    return d,a,r,[Chart(i,f,raw[i]) for i,f in enumerate(a)]
def get_model(line,parent=None):
    v=metrics(line['root'])
    model=steps(v,line['probes'])
    for nxt in line['accepted']:
        if v['name']==parent:break
        new=metrics(nxt)
        model=refresh(model,v,new,plan_for(nxt))
        v=new
    assert v['name']==(parent or line['parent'])
    return model
def ready_repeat(line):
    x=line['repeat']
    assert x and x['exact_route']
    return x
def codes():
    return {load_json(p)['key']:p.stem for p in (S/'plans').glob('*.json') if load_json(p)['role']!='repeat'}
def probe(line,axis):
    root=line['root']
    assert axis not in line['probe_axes'] and not line['trials']
    x=np.eye(5)[axis]*.72
    params=param_at(line,root)
    rec=repaired(root,params,x,1.)
    p=register(next_name(line),root,rec,'probe',line['chain'],dict(axis=axis,step=x,
        basis_goal=line['goal'],signed_change_units=['surface_rms_0.01mm']*3+['angle_0.2deg']*2))
    return p
def repeat_case(line):
    assert not line['repeat']
    root=line['root']
    candidates=[v for v in line['probes'] if metrics(v)['route']!='HOLD']
    reference=next((v for v in candidates if plan_for(v)['analysis']['axis']<3),candidates[0])
    x=from_exact(root,reference,reference)
    return register(next_name(line),root,x,'repeat',line['chain'],dict(reference=reference))
def prep_check(line):
    assert line['repeat'] and not line['check']
    root=line['root'];parent=metrics(root)
    assert root==line['parent'] and line['radius']==1. and not line['trials']
    model=get_model(line)
    z,solver=direction(parent,line,model,1.)
    if z is None:raise ValueError('joint direction unavailable')
    assert np.count_nonzero(abs(z)>1.e-6)>1
    # Both scales follow the SAME joint ray. This holdout is never a fitted
    # observation or a new parent. A trial still needs the full gate at R=1.
    rec=repaired(root,param_at(line,root),z*.5,.5)
    pred=assess_prediction(parent,line,model,rec,ready_repeat(line))
    assert pred['protected'] and pred['unrepresented_table_fraction']<.35
    assert pred['prediction']>pred['eps'] and pred['predicted_raw_drop']>0.
    pred.update(axis='joint',comparison=line['probes'],offline=solver,direction=z,proposal_scale=.5,
         measured_axes=model['indices'],slopes=model['G'],slope_order=['D']+KEYS+['soft_'+k for k in KEYS],
         explanation='Independent half-radius validation of the combined direction before full trial')
    return register(next_name(line),root,rec,'check',line['chain'],pred)
def evaluate_check(v,pre,obs):
    expected=pre['prediction']
    index=pre['index'];mode=pre['mode']
    from model_e import objective
    real=objective(values(obs),mode,index)-objective(values(v),mode,index)
    response=values(obs)-values(v)
    estimate=np.array(pre['prediction_vector'])-values(v)
    ratio=real/expected if abs(expected)>1.e-12 else None
    enough=abs(expected)>max(1.e-6,pre['repeat_error']*5)
    valid=obs['route']!='HOLD' and enough and ratio is not None and .30<=ratio<=3.
    return dict(name=obs['name'],axis=pre['axis'],observed=real,forecast=expected,ratio=ratio,valid=valid,
        confirmed=pre['comparison'],forecast_vector_delta=estimate,observed_vector_delta=response,
        peak_switch_ms=obs['peak_ms']-v['peak_ms'],roll_switch_ms=obs['roll_at']-v['roll_at'],
        parent_failed=v['failed'],child_failed=obs['failed'])
def offer(line,pure=False,reference=None):
    name=reference or line['parent'];v=metrics(name)
    model=get_model(line,name);rep=ready_repeat(line)
    disallow=set(line.get('failed_directions',[]))
    subset=[j for j,k in enumerate(model['indices']) if k not in disallow]
    if not subset:return None,dict(reason='no validated coordinate')
    radius=line['radius']
    x,res=direction(v,line,model,radius,pure=pure,subset=subset)
    details=dict(base=name,mode=domain(v,line),tested=model['indices'],disabled=sorted(disallow),solver=res,
             slopes=model['G'],keys=KEYS,probes=model['probes'],adjustments=[])
    if x is None:return None,details
    params=param_at(line,name)
    best=None
    strength=1.
    for n in range(5):
        # Reproject after every physical repair and evaluate in the mapped chart.
        corr=repaired(name,params,x*strength,radius)
        pred=assess_prediction(v,line,model,corr,rep)
        pred.update(dir_solver=res,direction=x,slopes=model['G'],slope_order=['D']+KEYS+['soft_'+k for k in KEYS],
             measured_axes=model['indices'],probes=line['probes'],history=line['accepted'],
             slope_source='full forward secants, updated with accepted steps only')
        adj=dict(scale=strength,r=corr['r'],prediction=pred['prediction'],eps=pred['eps'],protected=pred['protected'],
                 residual=pred['unrepresented_table_fraction'],map_error=pred['map_error'])
        key=make_key(corr['pose'],corr['fields'])
        if key in codes():adj['same_input']=codes()[key]
        details['adjustments'].append(adj)
        if pure:
            if 'same_input' in adj:return None,dict(details,reuse=adj['same_input'])
            if abs(corr['r']-radius)>.01*radius and corr['r']>0.:
                strength*=radius*.998/corr['r'];continue
            best=(corr,pred);break
        if 'same_input' not in adj and pred['protected'] and pred['prediction']>pred['eps'] and (
           pred['mode']=='advance' or pred['predicted_raw_drop']>0) and pred['unrepresented_table_fraction']<.35:
            best=(corr,pred);break
        if pred['prediction']<=pred['eps'] and pred['map_error']*2<pred['eps']:break
        strength*=.80
    if best is None:return None,dict(details,reason='prediction or physical guard')
    c,p=best;p.update(adjustments=details['adjustments'],focus_ms=dict(peak=v['peak_ms'],rise_end=v['rise_end_ms'],
              roll=v['roll_at'],side=v['side_at'],contact_switch=v['transfer_time']))
    if line.get('protocol_change'):p['protocol_change']=line['protocol_change']
    job=register(next_name(line),name,c,'advance_control' if pure else 'trial',line['chain'],p)
    return job,details
def contrast_pair(line):
    """Prefer the requested qualified pair. No imputation when it does not exist."""
    last=line['parent'];base=line['baseline']
    if base and base!=last:
        assert metrics(base)['eligible'] and metrics(last)['eligible']
        return base,last,'qualified'
    assert last!=line['root'] and last in line['accepted']
    return line['root'],last,'motion_only'
def cross(line,corner):
    assert line['chain']=='P' and line['accepted'] and corner in ('10','01')
    first,last,scope=contrast_pair(line)
    shape=last if corner=='10' else first;angle=last if corner=='01' else first
    record=from_exact(first,shape,angle)
    identity=make_key(record['pose'],record['fields'])
    previous={metrics(c)['key']:c for c in (first,last)}
    previous.update(codes())
    if identity in previous:return None,previous[identity]
    p=register(next_name(line),first,record,'cross','P',
        dict(corner=corner,old=first,new=last,scope=scope,shape_source=shape,angle_source=angle))
    return p,None
def record_effects(line):
    first,last,scope=contrast_pair(line)
    assert line['chain']=='P' and first and first!=last
    c={'00':first,**line['controls'],'11':last}
    if set(c)!={'00','01','10','11'}:return
    data={k:metrics(n) for k,n in c.items()}
    if any(v['route']=='HOLD' for v in data.values()):return
    for ij,v in data.items():
        assert v['sha_table']==data[ij[0]*2]['sha_table']
        assert v['angles_deg']==data[ij[1]*2]['angles_deg']
    contrasts=effects(*(data[k]['S6_mm'] for k in ['00','10','01','11']))
    dump(S/'attribution.json',dict(corners={k:dict(name=x['name'],route=x['route'],eligible=x['eligible'],
         S6_mm=x['S6_mm'],failed=x['failed'],table=x['sha_table'],angles=x['angles_deg']) for k,x in data.items()},
         effects=contrasts,scope=scope,qualified_effects=scope=='qualified' and all(v['eligible'] for v in data.values())))
def incorporate(line,p):
    """Apply an existing, independently audited result exactly once to its own lineage."""
    name=p['name'];op=p['role'];info=p['analysis']
    assert name not in line['history'] and p['chain']==line['chain']
    obs=metrics(name);par=metrics(p['parent'])
    assert obs['key']==p['key'] and p['parent_key']==par['key']
    if obs['route']=='HOLD':
        line['pause']='HOLD '+name
    elif op=='probe':
        line['probes'].append(name);line['probe_axes'].append(info['axis'])
    elif op=='repeat':
        line['repeat']=error_stats(metrics(info['reference']),obs)
        if not line['repeat']['exact_route']:line['pause']='repeat changed category'
    elif op=='check':
        res=evaluate_check(par,info,obs)
        line['check']=res
        if not res['valid']:
            line['failed_directions'].append(info['axis'])
            line['pause']='check sign, scale or peak switch'
    elif op=='trial':
        assert line['parent']==p['parent']
        decision=mark(par,obs,p,line)
        dump(S/'decisions'/(name+'.json'),decision)
        line['trials'].append(name)
        line['radius']=decision['next_radius']
        if decision['accepted']:
            line['parent']=name
            line['accepted'].append(name)
            if not line['baseline'] and obs['eligible']:
                line['baseline']=name
                if line['chain']=='S':
                    line['protect_raw']={k:.5*obs['raw'][k] for k in metrics(line['root'])['active']
                        if k not in ('net','steady') and obs['raw'][k]<0}
                    if line.get('joint'):line['protect_raw'][line['focus']]=obs['raw'][line['focus']]
        elif decision.get('opposite'):line['pause']='forecast sign reversed'
        elif len(line['trials'])>=2 and not load_json(S/'decisions'/(line['trials'][-2]+'.json'))['accepted']:
            line['pause']='two rejected trial designs'
    elif op=='cross':
        line['controls'][info['corner']]=name
    elif op=='advance_control':
        line['advance_control']=name
    else:raise ValueError(op)
    line['history'].append(name)
    return line
