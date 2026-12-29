"""Future-only trust-region verification. No COMSOL calls or launcher.
Compare two fully audited trajectories; score improvement cannot purchase stability.
"""
import numpy as np
def decide(*,mode,delta,radius,predicted,noise,old_s6,new_s6,old_raw,new_raw,
           old_model,new_model,comparable,physical_valid,complete,critical=False):
    # raw = signed violations for every hard screen, incl. categorical 0/1 guards;
    # model = signed proxy constraints, using the same fixed scaling as the predictor.
    def arrays(x,y):
        a,b=np.asarray(x,float),np.asarray(y,float)
        if a.ndim!=1 or b.shape!=a.shape or not a.size or not np.isfinite([a,b]).all():
            raise ValueError('missing or invalid evidence')
        return a,b
    def worst(a):return max(0.,float(a.max()))
    def stop(msg):return dict(state='HOLD',reason=msg,accept=False,ratio=None,next_radius=None)
    if not (comparable and physical_valid and complete):return stop('unverified evidence')
    old,new=arrays(old_raw,new_raw);c,d=arrays(old_model,new_model)
    if mode not in ('advance','restore') or not np.all(np.isfinite([delta,radius,predicted,noise,old_s6,new_s6])):
        return stop('bad inputs')
    if not (0<radius<=delta+1.e-10 and 0<delta<=2 and predicted>noise>=0):
        return stop('unsupported prediction')
    advance=mode=='advance'
    if advance and (worst(old)>0 or worst(c)>0):return stop('cannot advance from an invalid parent')
    if not advance and worst(c)<=0:return stop('no model violation to repair')
    real=(new_s6-old_s6)/6. if advance else worst(c)-worst(d)
    rho=real/predicted
    if real < -noise:return stop('opposite response, diagnose before retry')
    guard=np.all(new<=np.maximum(old,0.)) and np.all(d<=np.maximum(c,0.))
    # If a physical violation exists, the worst physical excess must fall too.
    if not advance and worst(old)>0:guard=guard and worst(new)<worst(old)
    ok=bool(guard and real>noise and rho>=.1)
    next_delta=delta
    if not ok or rho<.4:next_delta=delta/2
    elif rho>.75 and radius>=.8*delta and not critical:next_delta=min(2.,1.5*delta)
    state='REJECT'
    if ok:state='FEASIBLE' if worst(new)==worst(d)==0 else 'REPAIR_ONLY'
    return dict(state=state,accept=ok,ratio=rho,actual=real,next_radius=next_delta,
                S6_change_mm=new_s6-old_s6)
if __name__=='__main__':
    args=dict(mode='restore',delta=1.,radius=.9,predicted=.25,noise=.01,old_s6=16.,new_s6=14.,
        old_raw=[.5,-.1],new_raw=[.25,-.05],old_model=[.55,-.08],new_model=[.30,-.03],
        comparable=True,physical_valid=True,complete=True)
    def check(**kw):return decide(**{**args,**kw})
    assert check()['state']=='REPAIR_ONLY'
    assert check(new_s6=25.,new_raw=[.2,.001])['state']=='REJECT'
    assert check(new_raw=[.5,-.2])['state']=='REJECT'
    assert check(new_model=[.7,-.1])['ratio'] is None
    assert check(physical_valid=False)['ratio'] is None
    assert check(mode='advance')['state']=='HOLD'
    args.update(mode='advance',old_raw=[0,-.5],old_model=[0,-.48],new_model=[-.2,-.12],
                new_raw=[-.2,-.23],new_s6=17.5)
    assert check()['state']=='FEASIBLE' and abs(check()['ratio']-1)<1e-8
    assert check(new_raw=[.01,-.2])['state']=='REJECT'
    print('PASS: separate gain ratios, reject fresh violations, no score override, stop on opposite or invalid evidence.')
