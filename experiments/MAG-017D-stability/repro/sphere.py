"""Sphere exterior field and exact spatial Jacobian. SI inside; input to field() in metres."""
from pathlib import Path
import numpy as np
ROOT=Path(__file__).resolve().parent
from timing import R,BR,T,QX,QY,QZ,PHASE,spec,require_fixed
C=BR*R**3/3
MU0=4.e-7*np.pi
def rotor(phase,mode="matched"):
    if mode!="matched": raise ValueError("Rotation convention is fixed")
    a=np.asarray(phase)
    return np.stack([-np.cos(a),np.sin(a),np.zeros_like(a)],-1)
def source(h_mm=-QY,x_mm=QX,z_mm=QZ):
    if (h_mm,x_mm,z_mm)!=(-QY,QX,QZ):raise ValueError("Source must stay on fixed jig")
    return .001*np.array([QX,QY,QZ])
def drive(t,profile="parked",mode="matched",phase0=np.pi/2):
    if profile!='parked' or mode!='matched' or phase0!=np.pi/2:raise ValueError("Fixed phase and speed only")
    return rotor(2*np.pi*np.maximum(np.asarray(t)/T-2,0)+phase0,mode)
def field(p,unit,q=None):
    """Returns B[i] in T, G[i,j]=dB_i/dx_j in T/m. unit may include startup gain."""
    q=source() if q is None else np.asarray(q)
    r=np.asarray(p,dtype=float)-q
    d=np.linalg.norm(r,axis=-1,keepdims=True)
    if np.any(d<=R):raise ValueError("outside-sphere field only")
    n=r/d
    m=np.asarray(unit)
    s=np.sum(n*m,axis=-1,keepdims=True)
    b=C/d**3*(3*s*n-m)
    g=(3*C/d**4)[...,None]*(s[...,None]*(np.eye(3)-5*n[...,None]*n[...,None,:])
        +n[...,None]*m[...,None,:]+m[...,None]*n[...,None,:])
    return b,g

def b1():
    with np.load(ROOT/'data/B1_points.npz',allow_pickle=False) as f:return dict(f)
def static_b1():
    """Unstrained B1, no sedimentation. Full-amplitude rotating field. Components cos and sin."""
    m=b1();p=m['p_mm']*.001
    dv=m['vol_mm3'][:,:2]*1.e-9
    M=m['M_A_m'];q=source()
    cm=m['cm_mm']*.001
    mag=dv@M
    B,G=field(p[None,:,:],rotor(np.array([0,np.pi/2]))[:,None,:],q)
    # N, N m, reference-configuration integration over the two magnetic regions
    f=np.einsum('tnij,ni->tnj',G,mag)
    tau=(np.cross(mag,B)+np.cross(p-cm,f)).sum(axis=1)
    bycore=np.einsum('tnij,nk,ki->tkj',G,dv,M)
    means=np.einsum('tni,nk->tki',B,dv)/dv.sum(0)[None,:,None]
    # battery is not a hard magnet. Optional 017C energy +chi/2*(B.n)^2.
    axis=m['axis']
    chi_vol=.01/MU0*m['vol_mm3'][:,2]*1.e-9
    gg=np.einsum('tni,i->tn',B,axis)
    bat=-np.einsum('n,an,bnij,i->abj',chi_vol,gg,G,axis)
    return dict(center_mm=(dv.T@p/dv.sum(0)[:,None])*1000, B_basis=means, force_basis=f.sum(1), 
                core_force_basis=bycore,torque_basis=tau, battery_basis=bat,weight_N=m['mass_kg']*9.81)
def evaluate(s,phase):
    v=np.stack([np.cos(phase),np.sin(phase)],-1)
    return dict(B=np.einsum('...t,tki->...ki',v,s['B_basis']),
                F=v@s['force_basis'],F_core=np.einsum('...t,tki->...ki',v,s['core_force_basis']),
                F_bat=np.einsum('...a,...b,abj->...j',v,v,s['battery_basis']),
                torque=v@s['torque_basis'])
