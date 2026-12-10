"""Small physical tests using the same transfer kernel and floor law as the crawler."""
import argparse
from collections import Counter
import json
from pathlib import Path
import numpy as np
from design import CFG, SEED, decode, digest
from mpm import advance, contact


def torque(angle):
    dx=0.001
    x,y=np.meshgrid(np.arange(4)*dx/2,np.arange(4)*dx/2)
    X=np.c_[x.ravel(),y.ravel()]
    X-=X.mean(0)
    a=np.deg2rad(angle)
    R=np.array([[np.cos(a),-np.sin(a)],[np.sin(a),np.cos(a)]])
    pos=X@R.T+0.012
    n=len(X)
    vol=(dx/2)**2*0.003
    m=np.full(n,vol*1550)
    vel=np.zeros_like(pos)
    C=np.zeros((n,4))
    dt=1.e-5
    F=np.tile(R.ravel(),(n,1))
    _,_,_,_,_,_,err=advance(pos,vel,F,C,m,vol,np.full(n,5000.),np.full(n,5000.),
        np.full(n,55000.),dx,dt,0.12,-1.25*0.12,0.0045,0.,0.,0.,1,1,40,40,np.zeros(n,np.bool_))
    if err:
        raise RuntimeError(err)
    rel=pos-np.average(pos,axis=0,weights=m)
    L=np.sum(m*(rel[:,0]*vel[:,1]-rel[:,1]*vel[:,0]+dx**2/4*(C[:,2]-C[:,1])))
    expected=n*vol*55000*0.0045*np.cos(a)
    return dict(angle_deg=angle,torque_Nm=L/dt,expected_Nm=expected,
                net_force_N=np.linalg.norm((m[:,None]*vel).sum(0))/dt)


def slider(angle):
    mu=0.55
    a=np.deg2rad(angle)
    dt=1.e-3
    vx=vy=0.
    N=0.
    for _ in range(1000):
        free_y=vy-9.81*np.cos(a)*dt
        vx,vy=contact(vx+9.81*np.sin(a)*dt,free_y,mu)
        N+=vy-free_y
    expected=max(0,9.81*(np.sin(a)-mu*np.cos(a)))
    return dict(angle_deg=angle,v_m_s=vx,expected_m_s=expected,normal_impulse_per_kg=N)


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument("output",type=Path)
    path=parser.parse_args().output
    tests=[torque(x) for x in (0,90,180)]
    slides=[slider(x) for x in (15,40)]
    assert all(abs(r["torque_Nm"]-r["expected_Nm"])<1e-14 and r["net_force_N"]<1e-12 for r in tests)
    assert all(abs(r["v_m_s"]-r["expected_m_s"])<1e-10 for r in slides)
    assert contact(1.,0.1,0.55)==(1.,0.1)
    labels,_,status=decode(SEED)
    assert status=="ok"
    same=[np.array_equal(labels,decode(np.pad(SEED,(0,k)))[0]) for k in (8,24)]
    assert all(same)
    probes=[]
    for i in (0,3,6,10,22):
        p=np.pad(SEED,(0,24))
        p[i]+=0.45
        other,_,s=decode(p)
        probes.append(dict(index=i,delta=0.45,cells_changed=int((labels!=other).sum()),status=s))
    counts=np.bincount(labels.ravel())
    assert counts[1:].tolist()==[58,32,6,2]
    g=CFG["cell_m"]
    inertia=[]
    for k,(w,h) in enumerate(CFG["module_wh_cells"],3):
        y,x=np.where(labels==k)
        # Voxel centroid moment plus intrinsic square moment.
        m=CFG["rho"][k]*g*g*CFG["depth_m"]
        I=m*g*g*np.sum((x-x.mean())**2+(y-y.mean())**2+1/6)
        exact=m*w*h*g*g*(w*w+h*h)/12
        assert np.isclose(I,exact,rtol=1e-14,atol=0)
        inertia.append(dict(module=k,kg=m*w*h,kg_m2=I,analytic_kg_m2=exact))
    path.parent.mkdir(parents=True,exist_ok=True)
    pool=np.random.default_rng(22).uniform(-0.65,0.65,(1024,10))
    screened=Counter(decode(q)[2] for q in pool)
    path.write_text(json.dumps(dict(torque=tests,slider=slides,liftoff_velocity=contact(1.,0.1,0.55),
        geometry_only_screen={"seed":22,"counts":screened},
        labels_sha=digest(labels),integer_counts=counts.tolist(),inheritance=same,probes=probes,
        exact_geometric_inertia=inertia),indent=2),encoding="utf8")
    print("Passed magnetic torque, contact, resource, inertia and hierarchical decoding checks.")


if __name__=="__main__":
    main()

