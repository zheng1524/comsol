"""Constrained updates in the measured span. No simulation call inside geometry repair."""
from judge import *
from moves import Measure,move,PARTS,PLAN,project
from concurrent.futures import ThreadPoolExecutor
from itertools import combinations
NAMES=['D','tilt','lateral','weak']
def job(label,name):
    f=read(OUT/'frozen.json')
    assert f['files']=={k:filehash(ROOT/k) for k in f['files']}
    r=solve(label,name)
    if r['state']!='solved':raise RuntimeError(label+' incomplete')
    q=analyze(r)
    assert q['code']==r['code'] and q['settings']==read(AUD/'baseline.json')['settings']
    if not q['valid']:raise RuntimeError(label+' numerical validity '+str(q['failed']))
    return q
def batch(names):
    labels=list(dict.fromkeys(names))
    assert len(labels)<=2
    need=sum(not (TRIAL/(l+'.json')).exists() for l in labels)
    if need and not enough(1,need):raise Budget('remaining time or count insufficient '+str(names))
    status('COMSOL_batch',jobs=labels)
    with ThreadPoolExecutor(2) as ex:
        answers=list(ex.map(lambda t:job(t,t),labels))
    return {q['label']:q for q in answers}
def readout(label):return read(AUD/(label+'.json'))
def vec(q):return np.asarray(q['values'])
def switches(label):
    q=load(OUT/'tracks'/(label+'.npz'))
    a=q['ratio'][160:320]
    return [int(np.count_nonzero(np.diff((a>s).astype(int)))) for s in [.01,.1]]
def probes(j,base):
    plan=read(PLAN/f'R{j}_directions.json')
    assert plan['parent']==base['name']
    assert plan['design']==base['key'] and plan['fixed']==filehash(FIXED)
    rows=plan['rows']
    order=[x['name'] for x in rows]
    missing=[t for t in order if not (TRIAL/(t+'.json')).exists()]
    if missing and not enough((len(missing)+1)//2+1,len(missing)+(2 if j==1 else 1)):
        raise Budget('protect candidate reservations')
    for i in range(0,len(rows),2):
        batch(order[i:i+2])
    return plan
def reverse_if_needed(j,base,plan):
    p=PLAN/f'R{j}_review.json'
    if p.exists():
        review=read(p)
    else:
        flags=[];ref=np.array(switches(base['label']))
        for i,row in enumerate(plan['rows']):
            q=readout(row['name'])
            change=vec(q)-vec(base)
            jump=abs(switches(row['name'])-ref)
            flags.append(dict(id=row['name'],axis=i,switch_change=jump,
                near_floor=abs(change[0])<2*P['D_floor_mm'],
                failed=q['failed'],importance=abs(change[0])/row['metric_norm']))
        eligible=[a for a in flags if max(a['switch_change'])>0 or a['near_floor'] or a['failed']]
        k=max(eligible,key=lambda a:a['importance'])['axis'] if eligible else None
        review=dict(at=now(),reference=ref,flags=flags,reverse=None)
        if j==1 and k is not None and enough(2,3):
            name=f'R{j}_reverse'
            row=plan['rows'][k]
            x=Measure(base['name'])
            try:
                _,u,r=x.scaled(-np.array(row['coefficients']),row['rms'],name)
                build(name)
                review.update(reverse=name,axis=k)
            except (AssertionError,ValueError) as ex:
                review.update(skip='reverse geometry: '+str(ex)[:160])
        elif k is not None:review['skip']='time or first-round checks have priority'
        put(p,review)
    if review['reverse']:batch([review['reverse']])
    return review
def measure_span(m,plan):
    z=[]
    for x in plan['rows']:
        d,a,_=restore(x['name'])
        z.append(m.delta(d,a)[0])
    A=np.stack(z)
    M=A@A.T
    np.testing.assert_allclose(M,plan['M'],atol=1e-11,rtol=1e-8)
    return A,M
def local_model(base,plan,review,m,A,M):
    # Rows are outputs. Each column differentiates with respect to one realized probe unit.
    n=len(A)
    plus=np.stack([vec(readout(row['name']))-vec(base) for row in plan['rows']],axis=1)
    noise=np.array(P['noise'])[:,None]
    grad=plus.copy();credible=np.abs(grad)>noise
    curvature=np.zeros_like(grad)
    reverse=None
    for item in review['flags']:
        i=item['axis']
        if max(item['switch_change'])>=6 and i!=review.get('axis'):
            credible[:,i]=False
    if review['reverse']:
        k=review['axis'];other=readout(review['reverse'])
        d,b,_=restore(other['name'])
        dz=m.delta(d,b)[0];den=-np.linalg.solve(M,A@dz)[k]
        assert den>.7
        minus=(vec(base)-vec(other))/den
        slope=(den*plus[:,k]+minus)/(1+den)
        curvature[:,k]=np.abs(plus[:,k]-minus)/(1+den)
        ok=(minus*plus[:,k]>0)&(np.minimum(abs(minus),abs(plus[:,k]))>noise[:,0])&(curvature[:,k]<.8*abs(slope))
        credible[:,k]=ok
        grad[:,k]=slope
        reverse=dict(id=other['name'],axis=k,scale=den,negative_secant=minus,positive_secant=plus[:,k],kept=ok)
    grad[~credible]=0.
    # A direction without advance information must not enter solely to cancel a risk.
    grad[:,~credible[0]]=0.
    info=dict(at=now(),model=S['model'],base=base['name'],sources=[r['name'] for r in plan['rows']],
        secants=plus,measured_per_mm=plus/np.sqrt(np.diag(M)),usable=credible,gradient=grad,curvature=curvature,reverse=reverse,
        M=M,noise=P['noise'],units=NAMES,measured_span_only=True)
    put(PLAN/f"R{plan['round']}_slopes.json",info)
    return grad,curvature
def project_pair(M,grad,y):
    L=np.linalg.cholesky(M)
    G=np.linalg.solve(L,grad.T).T
    g=G[0]
    if np.linalg.norm(g)<1.e-10:raise ValueError('no reliable directional gain')
    free=P['step_RMS_mm']*g/np.linalg.norm(g)
    rows=[];bounds=[];valid=[]
    for i in range(1,4):
        if np.linalg.norm(G[i])<=1e-13:continue
        rows.append(G[i]);bounds.append(max(0.,P['guard'][i]-y[i]));valid.append(i)
    corr,info=project(free,rows,bounds)
    a=np.linalg.solve(L.T,free);b=np.linalg.solve(L.T,corr)
    active=[NAMES[valid[i]] for i in info['active']]
    angle=np.rad2deg(np.arccos(np.clip((free@corr)/max(np.linalg.norm(free)*np.linalg.norm(corr),1.e-20),-1.,1.)))
    return a,b,dict(eta=P['step_RMS_mm']/np.linalg.norm(g),active=active,angle=angle,kkt=info,valid=[NAMES[i] for i in valid],free=a,corrected=b)
def record(m,A,M,grad,curvature,base,trial,label,role):
    c,u,info=trial
    d,b,_=move(m.d,m.a,c)
    beta=np.linalg.solve(M,A@u)
    residual=np.linalg.norm(u-beta@A)/max(1e-15,np.linalg.norm(u))
    assert residual<.35 and abs(info['geometry']['gel']-10400)<.001 and abs(sum(info['geometry']['cores'])-2800)<.001
    contr=grad*beta[None,:]
    delta=contr.sum(1)
    assert np.allclose(delta,grad@beta)
    return dict(name=label,role=role,beta=beta,unexplained_norm=residual,change=delta,prediction=vec(base)+delta,contributions=contr,
        curvature_floor=curvature[0]@(beta**2),**info)
def candidates(j,base,plan,review):
    filename=PLAN/f'R{j}_prediction.json'
    if filename.exists():return read(filename)
    m=Measure(base['name'])
    A,M=measure_span(m,plan)
    grad,curv=local_model(base,plan,review,m,A,M)
    a,b,info=project_pair(M,grad,vec(base))
    W=np.stack([r['coefficients'] for r in plan['rows']])
    norm=lambda v:np.sqrt(v@M@v)
    same=norm(a-b)<1.e-9
    stalled=norm(b)<.0008
    target=min(P['step_RMS_mm'],norm(a) if stalled else norm(b))
    directions={'free':a}
    if not same and not stalled:directions['corrected']=b
    if j==2 and not stalled:directions={'corrected':b}
    attempts=[]
    for attempt in range(3):
        rows=[];ok=True;peaks=[]
        for role,v in directions.items():
            cc=v*target/norm(v)
            move_data=m.scaled(cc@W,target)
            t=record(m,A,M,grad,curv,base,move_data,f'R{j}_{role}',role)
            rows.append(t);peaks.append(t['peak'])
            ok=ok and t['geometry']['ok'] and abs(t['rms']/target-1)<.03 and t['peak']<=P['max_surface_mm']
        attempts.append(dict(goal=target,peaks=peaks,why=[r['geometry']['reason'] for r in rows]))
        if ok:break
        target*=min(.8,.18/max(peaks))
    put(PLAN/f'R{j}_sizing.json',attempts)
    if not ok:raise ValueError('no admissible common amplitude')
    assert max(r['rms'] for r in rows)/min(r['rms'] for r in rows)<1.05
    for row in rows:
        q,z,_=move(m.d,m.a,row['coefficients'])
        geom=inspect(q,z)
        assert geom['ok']
        tag=row['name']
        save(tag,q,z,geom,parent=base['name'],source='COMSOL_measured_subspace',move=row)
        build(tag)
        row['key']=restore(tag)[2]['key']
        row['repair_guard_overrun']=[NAMES[i] for i in range(1,4) if row['change'][i]>max(0,P['guard'][i]-base['values'][i])+P['noise'][i]]
        row['reuse']=next((s['name'] for s in rows if s['name']!=tag and s.get('key')==row['key']),None)
    rec=dict(at=now(),round=j,source=base['label'],base=base['name'],values=base['values'],model=S['model'],axes=[r['dir'] for r in plan['rows']],
        projection=info,same=same,stalled=stalled,candidates=rows,attempts=attempts)
    put(filename,rec)
    log('frozen predictions',j,[(r['role'],r['change'].tolist(),r['rms']) for r in rows])
    return read(filename)
def decide(j,base,pred):
    p=PLAN/f'R{j}_decision.json'
    if p.exists():return read(p)
    items=pred['candidates']
    runs=batch([x['name'] for x in items if not x.get('reuse')])
    rows=[];winner=None
    for t in items:
        label=t['reuse'] or t['name']
        a=runs[label];record=read(TRIAL/(label+'.json'))
        assert pred['at']<=record['start'] and t['key']==a['key']
        measured=vec(a)-vec(base)
        cycles=np.array(a['cycles'])-base['cycles']
        spread=.5*abs(cycles[:2].mean()-cycles[2:].mean())
        floor=max(P['D_floor_mm'],t['curvature_floor'],spread)
        reasons=list(a['failed'])
        if measured[0]<=floor:reasons.append('gain_within_noise_or_loss')
        entry=dict(id=t['name'],label=label,role=t['role'],admissible=not reasons,issues=reasons,actual=measured,
            gain_by_cycle=cycles,noise=floor,block_floor=spread,forecast_residual=measured-t['change'],
            aligned=(measured*np.asarray(t['change'])>0),guards=[NAMES[i] for i in range(1,4) if a['values'][i]>P['guard'][i]],
            held_out=True)
        rows.append(entry)
        if not reasons and (t['role']=='corrected' or pred['same']):winner=label
    dec=dict(at=now(),parent=base['label'],round=j,accepted=winner,rows=rows,projection_tested=len(runs)==2)
    if len(runs)==2:
        dif=rows[1]['actual']-rows[0]['actual']
        dec.update(cost_in_D=-dif[0],risk_reduction=-dif[1:])
    put(p,dec);log('decision',j,winner)
    return read(p)
def second(parent):
    p=PLAN/'R2_directions.json'
    if p.exists():return True
    s=read(PLAN/'R1_slopes.json')
    order=np.argsort(-np.abs(np.asarray(s['gradient'])[0])/np.sqrt(np.diag(s['M'])),kind='stable')
    n=next((u for u in [4,3,2] if enough((u+1)//2+1,u+1)),0)
    if not n:return False
    # Select the subspace from round 1 only. No reuse of any measured derivative.
    m=Measure(parent['name']);rows=[];vectors=[];failed=[]
    for k in order:
        tag='R2_'+PARTS[k]
        v=np.eye(4)[k]*[.048,.042,.062,.085][k]
        for h in [1.,.72]:
            try:
                c,u,t=m.scaled(v,h*(P['probe_RMS_mm'] if k!=1 else .013),tag)
                build(tag)
                rows.append(dict(name=tag,dir=PARTS[k],**t));vectors.append(u)
                break
            except (AssertionError,ValueError) as ex:
                failed.append(dict(id=tag,scale=h,why=str(ex)[:140]))
        if len(rows)>=n:break
    if len(rows)<2:return False
    A=np.stack(vectors);M=A@A.T
    assert np.linalg.cond(M)<4
    put(p,dict(parent=m.name,design=parent['key'],fixed=filehash(FIXED),at=now(),rows=rows,M=M,round=2,
         failed=failed,condition=np.linalg.cond(M),selection='rank by prior usable |gD| per mm, then fit afresh'))
    return True
def execute(name):
    base=readout('baseline')
    assert base['ok'] and base['name']==name
    finish='completed'
    for j in (1,2):
        if j==2 and not second(base):
            finish='insufficient remaining budget or independent admissible directions';break
        status('directions',round=j)
        plan=probes(j,base)
        review=reverse_if_needed(j,base,plan)
        status('predict',round=j)
        pred=candidates(j,base,plan,review)
        status('validate',round=j,prediction=filehash(PLAN/f'R{j}_prediction.json'))
        dec=decide(j,base,pred)
        if dec['accepted'] is None:
            finish='no accepted projected update';break
        base=readout(dec['accepted'])
    put(OUT/'end.json',dict(at=now(),last_accepted=base['name'],case=base['label'],reason=finish))
