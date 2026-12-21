"""Locked two-arm experiment. Scores and candidate screens are never reweighted."""
from lab import *
import traceback
import optimize
import threading
from boundary import skin as original_skin,eval_rbf
from concurrent.futures import ThreadPoolExecutor
from optimize import project
from propose import grads
from boundary import check,materials,TARGET
from tangent import displacement

RULE=read(ROOT/'rule.json')
NOISE=read(OLD/'directions.json')['noise']
UPDATE=OUT/'updates'
diagnostics=threading.local()

def cutting_surface(g,ref,a):
    """The provisional cutting plane may be outside the final feasible region.
    Extend only its iteration cap. Retraction and strict checks stay in 009.
    """
    try:
        return original_skin(g,ref,a)
    except ValueError as exc:
        if str(exc)!='face map did not converge':raise
    X,b,t,w=rows(g).T
    x0,u,v=ref.T
    scale=np.interp(x0,X,np.r_[-1,np.zeros(len(X)-2),1])
    origin=centers(g)[0]
    res=np.zeros(len(x0))
    for i in range(60):
        x=x0+scale*res
        y=(1-u)*.5*np.interp(x,X,b)+(1+u)*.5*np.interp(x,X,t)+u*res
        z=v*(.5*np.interp(x,X,w)+res)
        p=np.column_stack((x,y,z))
        update=eval_rbf(p,origin,a)
        error=abs(update-res).max()
        if i==17:previous=error
        if error<3e-11:
            diagnostics.extensions.append(dict(at_18=previous,iterations=i+1,residual=error))
            return p
        res=update
    raise ValueError('face map did not converge')

def prior(name,arm,k):
    if arm=='A' and k<=(3 if name=='U0' else 1):
        return OLD/'updates'/f'{name}_{k}.json'
    return UPDATE/f'{name}_{arm}{k}.json'

def gradient(name,arm,base):
    w=np.ones(F) if arm=='A' else RULE['F_weight']*(1-mask())+RULE['R_weight']*mask()
    if arm=='B' and base=='U0_0':
        return np.array([RULE['F_weight'],RULE['R_weight']])@grads(),True
    f=OUT/'gradients'/f'{base}_{arm}.json'
    if f.exists():
        np.testing.assert_allclose(w,read(f)['weights'])
        return np.array(read(f)['g']),True
    m=Grid(name).design(params(base))
    d=checkpoint(base,m)
    return reverse(m,d,base,arm,w),False

def guard():
    assert read(OUT/'gate.json')['phase_pass']
    assert RULE['return_bins']==[12,37] and RULE['F_weight']==25/15
    if (OUT/'hold.json').exists():raise RuntimeError('solver cross-check hold')

def search(name,arm):
    # optimize.cuts uses this binding; boundary.check and boundary.retract
    # use their original module binding with the original iteration cap.
    optimize.skin=cutting_surface
    base=f'{name}_0';radius=RULE['radius_mm']
    for k in range(1,RULE['attempts_per_arm']+1):
        guard()
        saved=prior(name,arm,k)
        if not saved.exists():
            start=stamp()
            tag=saved.stem
            log('start',tag,base,radius)
            x=flat(params(base))
            g,cached=gradient(name,arm,base)
            guard()
            diagnostics.extensions=[]
            t=time.perf_counter()
            try:
                y,rec=project(name,x,g,radius)
            except ValueError as exc:
                if str(exc)!='no feasible retraction':raise
                # A failed proposal still consumes the reserved update.
                rec=dict(tag=tag,base=base,accept=False,reason=str(exc),J0=score(base),J=None,
                    actual=np.zeros(989),cached=cached,next_radius=radius*.5,started=start,finish=stamp())
                put(saved,rec)
                log('infeasible',tag)
            else:
                assert rec['certificate']['feasible']
                delta=y-x
                peak=max(abs(np.concatenate(displacement(name,delta))))
                rec.update(tag=tag,base=base,actual=delta,direction_prediction=g@delta,
                      cutting_extensions=diagnostics.extensions,
                      peak_linear_mm=peak,radius=radius,cached=cached,projection_s=time.perf_counter()-t,
                      J0=score(base),started=start)
                put(LOC/(tag+'_plan.json'),rec)
                run=forward(tag,name,y)
                gain=run['J']-score(base)
                ok=bool(run['valid'] and gain>NOISE)
                rec.update(J=run['J'],delta=gain,accept=ok,next_radius=radius if ok else radius*.5,
                    reason='feasible_gain' if ok else ('physical_screen' if not run['valid'] else 'no_gain_over_noise'),
                    finish=stamp())
                put(saved,rec)
                log('decision',tag,run['J'],gain,ok)
        info=read(saved)
        assert info['base']==base
        if info['accept']:base=info['tag']
        radius=info['next_radius']
    return base

def main():
    guard()
    started=stamp()
    with ThreadPoolExecutor(4) as pool:
        jobs={n+a:pool.submit(search,n,a) for n in ('U0','H12p') for a in ('A','B')}
        picks={}
        for k,j in jobs.items():
            try:picks[k]=j.result()
            except Exception:
                log('failed',k);traceback.print_exc()
    if len(picks)!=4:raise RuntimeError('incomplete arms')
    result=OUT/'selected.json'
    if not result.exists():put(result,dict(best=picks,started=started,finish=stamp(),
        scores={k:score(t) for k,t in picks.items()}))
    assert read(result)['best']==picks
    log('locked',picks)
if __name__=='__main__':
    if len(sys.argv)==3:
        assert sys.argv[1] in ('U0','H12p') and sys.argv[2] in ('A','B')
        search(*sys.argv[1:])
    else:main()
