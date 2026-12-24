"""Prospective predictions, shared directional check, independent trial and diagnosis."""
from steps import *
def phase_stats(tag):
    t=trajectory(tag)
    q=t['patch'][160:320].reshape(4,4,10,17,4).sum((0,2,4))
    vx=t['slip_load'][160:320,:,:,0].reshape(4,4,10,17,4).sum((0,2,4))
    delta=np.diff(t['cm'][160::10,0]).reshape(4,4)
    v=q[2];a=v[11:13].sum();b=v[13:15].sum()
    return dict(quarters=delta.mean(0),q_by_cycle=delta,load=q/q.sum(1)[:,None],vx=1000*vx/np.maximum(q,1e-12),
                q3_share=a/v.sum(),q3_outer=b/v.sum(),q3_balance=(a-b)/v.sum(),q3_vx=1000*vx[2,11:13].sum()/max(a,1e-12),
                q3_outer_vx=1000*vx[2,13:15].sum()/max(b,1e-12))

def precheck(tag,A):
    p=PLAN/(tag+'_pair.json')
    if p.exists():return read(p)
    z,f=fields(tag);_,t=fields(A['id'])
    h=frozen()['FD_h'];base_grid=model(tag)
    pair=[]
    for sign in (1,-1):
        name=tag+('_fdP' if sign>0 else '_fdM')
        u=[x+(v-x)*(h*sign) for x,v in zip(f,t)]
        geo=inspect(u,z['Q'])
        same=np.array_equal(base_grid.index,Grid(z,.52,u).index)
        assert geo['ok'] and same,(geo,same)
        save(name,z,u,tag,scale=h*sign,towards=A['id'])
        pair.append(dict(id=name,hashes=hashes(u),same_grid=same))
    meta=dict(registered=now(),base=tag,trial=A['id'],direction='repaired material delta',h=h,pair=pair,
              columns=A['space']['columns'],slope=A['prediction'],predicted_difference=2*h*np.array(A['prediction']))
    put(p,meta);log('FD prediction',tag,meta['slope'])
    return read(p)

def verify_pair(tag,A):
    p=PLAN/(tag+'_verified.json')
    if p.exists():return read(p)
    meta=precheck(tag,A);h=meta['h']
    labels=[r['id'] for r in meta['pair']]
    obs=pool2(observe,labels)
    baseline=np.array(result(tag)['outputs'])
    plus,minus=[np.asarray(r['outputs']) for r in obs]
    slopes=(plus-minus)/(2*h)
    a=np.array(meta['slope'])
    reported=slopes[:len(a)]
    low=np.array(frozen()['FD_delta_floor'][:len(a)])
    signal=np.minimum(abs(reported*h),abs(a*h))>low
    error=abs(reported-a)/np.maximum(abs(reported),low/h)
    tests=signal&(error<=frozen()['FD_rel_error'])
    verified=[n for n,t in zip(meta['columns'],tests) if t]
    t0,t1=[trajectory(t) for t in labels]
    q0,q1=[t['ratio'][160:320] for t in [t0,t1]]
    out=dict(time=now(),base=tag,columns=meta['columns'],center=slopes,prediction=a,plus=(plus-baseline)/h,minus=(baseline-minus)/h,
             abs_error=abs(reported-a),rel_error=error,signal=signal,verified=verified,weak_threshold_flips=((q0<.1)!=(q1<.1)).sum(),
             support_flips=((q0<.01)!=(q1<.01)).sum(),patch_flips=((t0['patch'][160:320]>1e-10)!=(t1['patch'][160:320]>1e-10)).sum(),
             pair_ok=[o['ok'] for o in obs])
    put(p,out);log(tag,'FD central',slopes,'error',error,'verified',verified)
    return read(p)
def judge(plan):
    tag=plan['id'];parent=plan['base']
    r=observe(tag);r0=result(parent)
    act=np.asarray(r['outputs'])-np.asarray(r0['outputs'])
    pred=np.array(plan['prediction'])
    ok=bool(r['ok'] and act[0]>frozen()['noise_D'])
    out=dict(id=tag,base=parent,registered=plan['registered'],completed=r['completed'],actual=act,predicted=pred,
             residual=act[:len(pred)]-pred,eligible=ok,reason=r['issues'] or ([] if ok else ['D<=noise']),
             phase=phase_stats(tag),base_phase=phase_stats(parent))
    put(OUT/'tests'/(tag+'.json'),out);log('trial',tag,'gain',act,'eligible',ok)
    return out
def source():
    tag=BASE[0]
    s=Space(tag,grads(tag))
    A=s.plan('A')
    check=verify_pair(tag,A)
    assert 'D' in check['verified'],'D derivative failed'
    return judge(A)
def controls():
    tag=BASE[0];s=Space(tag,grads(tag))
    valid=read(PLAN/(tag+'_verified.json'))['verified']
    assert 'D' in valid
    proposals=[s.plan(k,valid) for k in ('B','C')]
    return pool2(judge,[p for p in proposals if 'alias' not in p])
if __name__=='__main__':
    with exclusive():source()
