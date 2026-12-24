"""Same first feasible seed, short controls only. No scores and no ranking."""
from material import *
from mechanics import *
from geometry import birth,inspect
from account import *
from adjoint import backward

def sample():
    rng=np.random.default_rng(3109)
    for j in range(8):d=birth(rng)
    fields,rec=decode(d)
    assert rec['ok']
    return d,fields,rec

def pilot():
    fn=OUT/'pilot.json'
    if fn.exists():
        assert read(fn)['model']==physics
        return
    d,f,geo=sample()
    m=Grid(d,.55,f)
    B=np.stack([loads(3*PER+k*STRIDE)[0] for k in range(40)])
    np.testing.assert_allclose(np.linalg.norm(B,axis=1),np.sqrt(562.5)*.001,atol=1e-14)
    np.testing.assert_allclose(B[:30,0],B[10:,1],atol=1e-14)
    assert not loads(2*PER)[0].any() and loads(PER//2)[1]==.00981
    torques=[]
    for b in B[[0,10]]:
        forces=np.zeros_like(m.x0)
        elastic(m.x0,forces.copy(),*arrays(m)[:7],b,forces,np.zeros(len(forces)))
        exact=np.cross(np.r_[m.prop[:,2:].sum(0),0.],b)
        actual=np.cross(m.x0,forces).sum(0)
        np.testing.assert_allclose(actual,exact,atol=1e-6)
        np.testing.assert_allclose(forces.sum(0),0.,atol=1e-7)
        torques.append(dict(exact_uNm=exact,measured_uNm=actual,net_mN=forces.sum(0)))
    assert KW==416 and EPS==.36 and V0==.005 and abs(10400*1.07+2800*1.876+1302-17682.8)<1e-8
    out=dict(model=physics,tag='3109_007',geometry=geo,diffuse=m.info(),B_mT=1000*B,torques=torques,inertia=m.Is)
    log(m.info())
    def test(label,mu,steps,mode=0,model=m):
        path=LOC/('pilot_'+label+'.npz')
        model.mu=float(mu)
        if path.exists():
            data=load(path)
            assert str(data['model'])==physics
            return data
        with charge(label,'F',steps) as r:
            data=run_forward(model,steps,mode)
            if 'failure' in data:
                r['actual_steps']=data['failure']
                raise ArithmeticError('pilot '+label)
            pack(path,False,model=physics,**data)
        return data
    free=test('zero',.55,125,1)
    out['unloaded']=abs(free['x'][-1]-m.x0).max()
    n=3500
    a=test('settleH',.55,n,2);b=test('settleL',.18,n,2)
    z=test('frictionless',0.,n,2);rep=test('repeat',.55,n,2)
    out.update(repeat=abs(a['cm']-rep['cm']).max(),mu_effect=abs(a['x']-b['x']).max(),
               frictionless_drift=np.ptp(z['cm'][:,0]),settle_slips=a['stats'][:,3:5].max(0),
               det=[a['stats'][:,0].min(),a['stats'][:,1].max()],motion=a['R'][-1,:,0]-m.R0[:,0],
               compression=a['stats'][:,2].max(),weight=a['stats'][-1,5]/(m.total*G0*DT*STRIDE))
    assert out['unloaded']<1e-8 and out['frictionless_drift']<1e-7 and out['mu_effect']>1e-7
    assert out['det'][0]>.5 and out['det'][1]<1.6 and max(out['settle_slips'])<1
    # H and L are replayed independently. L is also used to check the parameterized friction VJP.
    m.mu=.18
    path=LOC/'pilot_reverse.npz'
    if not path.exists():
        with charge('settleL_adjoint','R',n):
            g,info=backward(m,b,{n//STRIDE:1.,2:-1.})
            pack(path,False,model=physics,g=g,replay=info['checkpoint_error'])
    grad=load(path);assert str(grad['model'])==physics
    v=[(np.cos(XYZ[:,0]/6+i)*np.sin(XYZ[:,1]/4+i)*np.cos(XYZ[:,2]*.4)).reshape(SH)*1.e-5 for i in range(len(f))]
    v=[a*np.minimum(abs(h)*3,1.) for h,a in zip(f,v)]
    pred=sum((h*u).sum() for h,u in zip(grad['g'],v))
    vals=[]
    for sign in [1,-1]:
        trial=[h+sign*u for h,u in zip(f,v)]
        assert inspect(trial,d['Q'])['ok']
        mm=Grid(d,.18,trial)
        assert np.array_equal(mm.index,m.index)
        y=test('shortFD'+str(sign),.18,n,2,mm)
        vals.append(y['cm'][-1,0]-y['cm'][2,0])
    fd=(vals[0]-vals[1])/2
    error=abs(fd-pred)/max(abs(pred),abs(fd),1e-12)
    out.update(relative=error,predicted=pred,measured=fd,replay=float(grad['replay']),ok=bool(error<.05 and out['repeat']<1e-9))
    put(fn,out);log(out['ok'],pred,fd,error)
if __name__=='__main__':
    with exclusive():pilot()

