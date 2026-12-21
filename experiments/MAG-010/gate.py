"""Test frozen segment forecasts, duty-cycle contrasts, nonlinearities and time-step sensitivity."""
from lab import *
from propose import grads
import hashlib

def metrics(a):
    return np.r_[a,a.sum(),a[1]-.625*a.sum()]

def assess(group,choice,Ghalf):
    base=xcm('U0_0')
    curves=np.array([xcm(group+'_'+s)-base for s in ('pos','neg')])
    A=np.array([sections(u) for u in curves])
    P=np.array(choice['predictions'])
    steps=np.array([choice[s]['x'] for s in ('pos','neg')])
    for tag,dx in zip(('pos','neg'),steps):
        np.testing.assert_allclose(flat(params(group+'_'+tag)),dx,rtol=0,atol=1e-10)
    assert np.allclose(grads()@steps.T,P.T)
    pm=np.array([metrics(p) for p in P])
    am=np.array([metrics(a) for a in A])
    error=abs(pm-am)/np.maximum(1e-14,np.maximum(abs(pm),abs(am)))
    odd,even=(am[0]-am[1])/2,(am[0]+am[1])/2
    ref=metrics(Ghalf@((steps[0]-steps[1])/2))
    dt_change=abs(ref-(pm[0]-pm[1])/2)
    # Also report drift in the baseline itself independently of directional change.
    baseDrift=metrics(np.array(read(OUT/'halftime.json')['contribution'])-sections(base))
    noise=max(1.e-8,10*max(abs(metrics(sections(xcm('U0_repeat')-base)))))
    lim=3*np.maximum(np.maximum(abs(even),noise),dt_change)
    alt=[]
    for i,j in read(OUT/'pair_plan.json')['boundaries']:
        v=mask(i,j)
        d=(curves[0]-curves[1])/2
        a=sections(d,v)
        alt.append(dict(i=i,j=j,move=a,contrast=a[1]-v.mean()*a.sum()))
    # Remove both amplitude scaling and a first-order cyclic shift of the
    # baseline displacement increments. Compare the remaining signal to
    # the even component of the measured +/- pair.
    a=profile(base)
    shift=(np.roll(a,-1)-np.roll(a,1))/2
    X=np.c_[a,shift]
    d=profile((curves[0]-curves[1])/2)
    e=profile((curves[0]+curves[1])/2)
    coef=np.linalg.lstsq(X,d,rcond=None)[0]
    res=d-X@coef
    norm=np.linalg.norm
    frac=norm(res)/norm(d)
    tests=dict(signs=bool((pm*am>0).all()),accuracy=bool((error<.2).all()),
        net_significant=abs(odd[2])>lim[2],contrast_significant=abs(odd[3])>lim[3],
        edge_stable=all(r['contrast']*odd[3]>0 and abs(r['contrast'])>lim[3] for r in alt),
        shape_specific=frac>.10 and norm(res)>3*norm(e))
    return dict(predicted=pm,measured=am,relative=error,half_dt=ref,dt_change=dt_change,baseline_drift=baseDrift,
        odd=odd,even=even,noise=noise,limit=lim,boundary=alt,scaling_shift=coef,residual_fraction=frac,
        wave_even=norm(e),wave_residual=norm(res),wave_odd=d,wave_after_fit=res,
        adjusted_per_duty=odd[:2]/[.375,.625],tests=tests,passed=all(tests.values()))

def main():
    plan=read(OUT/'forecast.json')
    assert hashlib.sha256((OUT/'forecast.json').read_bytes()).hexdigest()==read(OUT/'pair_plan.json')['forecast_sha256']
    half=grads('U0_0_dt2')
    data={k:assess(k,plan['entries'][k][j],half) for k,j in plan['selection'].items()}
    for k,r in data.items():
        print(k,'odd',r['odd'],'halfdt',r['half_dt'],'maxerr',r['relative'].max(),
              'limit',r['limit'],'wave residual',r['residual_fraction'],r['tests'])
    ok=any(r['passed'] for r in data.values())
    dest=OUT/'gate.json'
    result=dict(phase_pass=ok,tests=data)
    if not dest.exists():put(dest,dict(result,assessed=stamp()))
    else:
        assert read(dest)['phase_pass']==ok
        for k,r in data.items():np.testing.assert_allclose(read(dest)['tests'][k]['odd'],r['odd'])
    print('phase gate',ok)
if __name__=='__main__':main()
