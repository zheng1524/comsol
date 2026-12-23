"""Small, scored warmup, units and replay checks. Not a stride measurement."""
from material import *
from account import charge
from mechanics import *
from adjoint import backward

def static(m):
    B=np.array([loads(3*PER+i*STRIDE)[0] for i in range(40)])
    np.testing.assert_allclose(np.linalg.norm(B,axis=1),np.sqrt(562.5)*.001,atol=1e-12)
    np.testing.assert_allclose(B[:30,0],B[10:,1],atol=1e-12)
    assert B[0,0]>0 and B[10,1]>0 and np.max(abs(B[:,2]))==0 and not loads(PER*2)[0].any()
    torque=[]
    for b in B[[0,10]]:
        f=np.zeros_like(m.x0);n=np.zeros(len(f))
        elastic(m.x0,f.copy(),*arrays(m)[:7],b,f,n)
        exact=np.cross(np.r_[m.prop[:,2:].sum(0),0.],b)
        actual=np.cross(m.x0,f).sum(0)
        np.testing.assert_allclose(actual,exact,atol=1.e-7)
        torque.append(dict(expected_uNm=exact,measured_uNm=actual))
    a=[interp(f,iw=m.iw) for f in m.fields]
    w=phase(np.array(a).T,m.box,m.port)[0]
    z=phase(np.array([a[0],*a[:0:-1]]).T,m.box,m.port)[0]
    np.testing.assert_allclose(w[:,1:-1],z[:,1:-1][:,::-1],atol=1.e-14)
    return dict(B_mT=B*1000,torque=torque,min_fraction=w.min(),max_sum=w.sum(1).max(),
                active=m.info(),volume=amounts(m.fields,m.c))

def main():
    dest=OUT/'pilot.json'
    if dest.exists() and read(dest)['ok']:return
    tag=read(BASE/'selection.json')['2']['chosen'][0]
    d=design(tag)
    m=Grid(d)
    log(tag,m.info())
    tests=static(m)
    n=3500
    with charge('free','F',125):
        free=run_forward(m,125,True)
        tests['unloaded']=abs(free['x'][-1]-m.x0).max()
        assert tests['unloaded']<1.e-7
    with charge('settle','F',n):
        z=run_forward(m,n)
    with charge('repeat','F',n):
        z1=run_forward(m,n)
    tests['repeat']=abs(z1['cm']-z['cm']).max()
    tests['settle']=[z['stats'][:,0].min(),*z['stats'][:,1:4].max(0)]
    tests['weight_fraction']=z['stats'][-1,4]/(m.total*G0*DT*STRIDE)
    testterms={n//STRIDE:1.,2:-1.}
    with charge('replay-check','R',n):
        g,tests['reverse']=backward(m,z,testterms)
    # Independent short-time combined derivative. Full manufacturing-projected test is separate.
    v=[np.cos(XYZ[:,0]/6.+i)*np.sin(XYZ[:,1]/4.+i)*np.cos(.4*XYZ[:,2]) for i in range(len(g))]
    v=[a.reshape(SH)*1.e-4 for a in v]
    pred=sum((a*b).sum() for a,b in zip(g,v))
    vals=[]
    for s in (1,-1):
        model=Grid(d,fields=[a+s*b for a,b in zip(m.fields,v)])
        assert np.array_equal(model.index,m.index)
        with charge('pilot-fd'+str(s),'F',n):
            y=run_forward(model,n)
            vals.append(y['cm'][-1,0]-y['cm'][2,0])
    fd=(vals[0]-vals[1])*.5
    error=abs(fd-pred)/max(abs(fd),abs(pred),1.e-12)
    tests.update(tag=tag,steps=n,predicted=pred,measured=fd,relative=error,finished=now(),
        ok=bool(error<.05 and tests['repeat']<1.e-9 and tests['settle'][0]>.5 and tests['settle'][1]<1.6))
    put(dest,tests)
    log('pilot',tests['ok'],tests['settle'],pred,fd,error)
    assert tests['ok']
if __name__=='__main__':main()
