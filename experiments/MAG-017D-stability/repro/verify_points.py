"""Recompute deformed fields and external forces directly from Q1 node displacements."""
import numpy as np
from sphere import field,drive,source,MU0
def basis():
    gc=np.indices((2,2,2)).reshape(3,-1).T[[0,4,2,6,1,5,3,7]]
    gp=(1+(2*gc-1)/np.sqrt(3))/2
    wt=np.where(gc[None],gp[:,None,:],1-gp[:,None,:])
    h=np.array([102.,20.,26.])/np.array([32.,6.,8.])
    N=wt.prod(2)
    grad=N[:,:,None]/wt*(2*gc[None]-1)/h
    return N,grad,h
def sample(g,u_mm,t,cfg,details=False):
    # solver exports displacements in nm. Convert to mm before calling.
    N,grad,h=basis()
    pts=(g['x']+u_mm)[g['e']]
    p=np.einsum('eia,qi->eqa',pts,N).reshape(-1,3)*.001
    F=np.einsum('eia,qib->eqab',pts,grad).reshape(-1,3,3)
    if np.min(np.linalg.det(F))<=0:raise ValueError('inverted element')
    q=source(cfg['h'],cfg['x'],cfg['z'])
    B,G=field(p,drive(t,cfg['profile'],cfg['direction'],np.deg2rad(cfg['phase'])),q)
    dv=g['gauss'].reshape(-1,10)[:,1:4]*h.prod()/8*1e-9
    M=np.pad(g['M'],((0,0),(0,1)))
    m=np.einsum('nij,nj->ni',F,dv[:,:2]@M)
    f=np.einsum('nij,ni->j',G,m)
    b=F@g['axis'];n=b/np.linalg.norm(b,axis=1)[:,None]
    induced=-.01/MU0*dv[:,2,None]*np.sum(B*n,axis=1,keepdims=True)*n
    fi=np.einsum('nij,ni->j',G,induced)
    bint=dv[:,:2].T@B
    rec=np.r_[f,fi,bint.ravel()]
    if details:
        rotated=F@M.T
        coref=np.einsum('nij,nik,nk->kj',G,rotated,dv[:,:2])
        return rec,coref
    return rec
def verify(g,raw,t,mag,cfg):
    n=len(t)
    if raw.shape!=(n,1+3*len(g['x'])):raise ValueError('NODE shape')
    np.testing.assert_array_equal(raw[:,0],np.arange(n))
    u=raw[:,1:].reshape(n,3,-1).transpose(0,2,1)*1e-6
    np.testing.assert_array_equal(u[0],0)
    cm=g['mass']/g['mass'].sum()@(g['x']+u)
    np.testing.assert_allclose(cm,t[:,2:5]*1000/t[:,1,None],rtol=0,atol=1e-6)
    per_core=[]
    for i in range(n):
        z,per=sample(g,u[i],t[i,0],cfg,True)
        per_core.append(per.ravel())
        np.testing.assert_allclose(per.sum(0),z[:3],atol=1.e-10)
        np.testing.assert_allclose(z[:6],mag[i,1:7],rtol=1e-5,atol=5e-7)
        np.testing.assert_allclose(z[6:],mag[i,7:13],rtol=1e-5,atol=2e-13)
    return np.column_stack([t[:,0],per_core])
