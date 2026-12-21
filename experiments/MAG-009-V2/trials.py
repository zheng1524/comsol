"""Budgeted integrations. Checkpoints stay local. Every attempt reserves a slot."""
import time
import numpy as np
from mapping import S,OUT,CACHE,zero,Grid,put,read,parts,flat,rot
from mechanics import DT,STEPS,elastic,friction,arrays,bonds,run_forward
from adjoint import backward

WORK=CACHE/OUT.name
FPC=S["frames_per_cycle"]
def qload(p):
    return {k:np.array(v) for k,v in read(p).items()}
def precheck():
    out=OUT/'precheck.json'
    if out.exists():return
    start=time.perf_counter()
    m=Grid("U0")
    m.design(zero(m.g))
    field=np.zeros(3)
    V=np.zeros_like(m.x0)
    def check_forces(sign):
        a=arrays(m);prop=m.prop.copy()
        prop[:,2]=m.M*m.V[:,1 if sign==1 else 2]*sign
        f=np.zeros_like(V)
        elastic(m.x0,V,*a[:6],prop,np.array([0.,.03,0.]),f,np.zeros(len(V)))
        moment=np.cross(m.x0,f).sum(0)
        expected=.03*prop[:,2].sum()
        assert abs(moment[2]-expected)<1e-6 and abs(f.sum(0)).max()<1e-6
        return moment
    moments=[check_forces(s) for s in [1,-1]]
    q=rot(np.array([.25,-.12,.16]))[0]
    R=m.R0.copy()
    R[0]+=[1,2,-.1]
    R[3:]=q
    x=R[0]+m.local@q.T
    f=np.zeros_like(V)
    force,tau,slip=bonds(x,V,R,m.bond,m.local,m.Is,field,f)
    assert max(abs(force).max(),abs(tau).max(),slip)<1.e-6
    j,k=friction(.01,-.02,.04,.025)
    assert 0<k<1 and j>0 and (1-k)*np.hypot(.01,.04)<=.55*j
    d=run_forward(m,250,True)
    drift=np.abs(d['x']-m.x0).max()
    assert drift<1e-10
    fall=run_forward(m,2500)
    assert fall['stats'][:,4].sum()>0 and fall['stats'][:,5].sum()>0
    assert abs(fall['R'][:,3:].transpose(0,2,1)@fall['R'][:,3:]-np.eye(3)).max()<1.e-9
    put(out,dict(moment_uNm=moments,rotated_bond_mm=slip,net_bond=force,unloaded_drift_mm=drift,
        test_contact=[j,k],fall_max=fall['stats'].max(0),seconds=time.perf_counter()-start,
        freefall_steps=2500,rest_steps=250))
    print("short tests passed",flush=True)

def model(name,level):
    return Grid(name,level)
def trial(m,tag,q):
    path=OUT/'runs'/f'{tag}.json'
    qpath=OUT/'designs'/f'{tag}.json'
    m.design(q)
    if path.exists():
        r=read(path)
        assert r['status']=='complete' and m.level==r['level'] and m.name==r['start']
        assert np.allclose(flat(qload(qpath)),flat(q),atol=1e-11,rtol=0)
        return r
    path.parent.mkdir(exist_ok=True,parents=True)
    WORK.mkdir(exist_ok=True,parents=True)
    assert len(list(path.parent.glob('*.json')))<S["max_steps"]
    put(qpath,q)
    r=dict(tag=tag,start=m.name,level=m.level,status='started',dt_ms=DT,**m.info())
    put(path,r)
    print("start",tag,flush=True)
    start=time.perf_counter()
    d=run_forward(m)
    sec=time.perf_counter()-start
    xcm=d['cm'][:,0]
    i=4*FPC
    j=(xcm[-1]-xcm[i])/4
    st=d['stats']
    Q=d['R'][:,3:]
    t=d['R'][:,0,1]-3.25*Q[:,1,1]
    r.update(status='complete',J=j,steps=np.diff(xcm[i::FPC]),forward_s=sec,nsteps=STEPS,
        det_min=st[:,0].min(),det_max=st[:,1].max(),occupied_pen_mm=st[:,2].max(),
        bond_mm=st[:,3].max(),min_port_center_mm=t.min(),ortho_err=abs(Q.transpose(0,2,1)@Q-np.eye(3)).max(),
        friction_work_magnitude=st[:,5].sum(),support_ratio=st[i+1:,4].sum()/(m.total*.00981*480),
        min_rigid_vertical=Q[:,1,1].min(),lateral_mm=d['cm'][-1,2]-d['cm'][i,2])
    np.savez(WORK/(tag+'.npz'),**d)
    dest=OUT/'tracks'
    dest.mkdir(exist_ok=True)
    np.savez_compressed(dest/(tag+'.npz'),cm=d['cm'],R=d['R'],stats=st,
        displacement=np.rint((d['x'][::2]-m.x0)*1000).astype('i2'),nodes=m.nodes,
        offset=m.offset,cell=m.cells,phases=m.V)
    put(path,r)
    print("done",tag,round(j,9),r['steps'],sec,flush=True)
    return r

def gradient(m,tag):
    path=OUT/'gradients'/f'{tag}.json'
    if path.exists():return np.array(read(path)['g'])
    start=time.perf_counter()
    with np.load(WORK/(tag+'.npz')) as f:
        d=dict(f)
    m.design(qload(OUT/'designs'/f'{tag}.json'))
    g,info=backward(m,d,{4*FPC:-.25,8*FPC:.25})
    assert np.isfinite(g).all()
    put(path,dict(g=g,norms=[np.linalg.norm(v) for v in parts(g).values()],reverse_s=time.perf_counter()-start,**info))
    print("gradient",tag,read(path)['norms'],time.perf_counter()-start,flush=True)
    return g
if __name__=='__main__':
    precheck()
    for name in ['U0','H12p']:
        m=model(name,'nominal')
        trial(m,name+'_0',zero(m.g))
        gradient(m,name+'_0')
