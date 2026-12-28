"""Transpose of MAG-015 material construction including all five implicit level corrections."""
from mapping import *

def pullback(name,z):
    FIXED=lattice(name)
    d,a,r=restore(name)
    ix=load(FIXED)['ix']
    p=sample()[2][ix].reshape(-1,3)
    iw=simplex(p)
    hs,q1,q2,bh,ch=read(OUT/'imports'/(name+'.json'))['shifts_mm']
    idx=grid([np.arange(k) for k in NGRID])[ix]
    ids=np.ravel_multi_index((idx[:,None]*2+corner).transpose(2,0,1),NGRID*2)
    block=z[ids].reshape(-1,2,1,2,1,2,1,9)
    # Octant averages use 36 points. Contact slice averages use 9.
    h0=np.broadcast_to(block[...,:5]/36,(len(ix),2,3,2,4,2,3,5)).copy()
    h0[...,:3]+=block[...,5:].transpose(0,1,2,3,7,5,6,4)/9
    w=h0.reshape(-1,5)
    e=expit(rate*(interp(a[0],iw=iw)+hs))
    bat,pcb=rigid(p,d)
    b=expit(rate*(bh-bat));c=expit(rate*(ch-pcb));shell=e*(1-b)*(1-c)
    m=softmax(rate*np.column_stack([np.zeros(len(e)),interp(a[1],iw=iw)+q1,interp(a[2],iw=iw)+q2]),axis=1)
    v=m[:,1:]
    # The two core offsets solve a coupled volume system with RHS independent of shape.
    jac=rate*(np.diag(shell@v)-v.T@(shell[:,None]*v))
    partial=rate*(shell[:,None]*v*(w[:,1:3]-(m*w[:,:3]).sum(1)[:,None])).sum(0)
    lam=np.linalg.solve(jac.T,partial)
    w[:,1:3]-=lam
    s=(m*w[:,:3]).sum(1)
    h_core=rate*shell[:,None]*v*(w[:,1:3]-s[:,None])
    # Fixed PCB and battery pose. Their diffuse occupancy still depends on the shell.
    def mean(y,u):return (y@u)/u.sum()
    pc=mean(w[:,4]-s,e*(1-b)*c*(1-c))
    hb=(1-c)*s+c*(w[:,4]-pc)
    bc=mean(w[:,3]-hb,e*b*(1-b))
    he=(1-b)*hb+b*(w[:,3]-bc)
    ec=mean(he,e*(1-e))
    h_shell=rate*e*(1-e)*(he-ec)
    raw=np.stack([transpose(iw,w) for w in [h_shell,*h_core.T]])
    assert np.max(abs(raw.sum(axis=(1,2,3))))<1e-9*max(1,np.linalg.norm(raw))
    return raw
