"""Differential of seed surfaces for the metric, controls and rank tests.
No template actions or post-hoc regressions are used here.
"""
import numpy as np
from functools import lru_cache
from scipy import sparse as sp
from mapping import SEEDS,bernstein,bay,DIMS,kernel
from boundary import refskin,skin,component_xyz,patches,lin

def face_data(p,t):
    u=p[t]
    n=.5*np.cross(u[:,1]-u[:,0],u[:,2]-u[:,0])
    w=np.linalg.norm(n,axis=1)
    return u.mean(1),n/w[:,None],w

@lru_cache(4)
def metric_data(name,h=1.05):
    g=SEEDS[name]
    ref,tri,_=refskin(name,h)
    p,n,w=face_data(skin(g,ref,np.zeros(931)),tri)
    axis=np.argmin(np.ptp(ref[tri],axis=1),1)
    c,Q,_=bay(g,np.zeros(6))
    keep=~((n[:,1]<-.1)&(abs(p[:,0]-c[0])<3)&(abs(p[:,2])<4))
    p,n,w,axis=p[keep],n[keep],w[keep],axis[keep]
    A=kernel(p,g).multiply(abs(n[np.arange(len(n)),axis])[:,None]).tocsr()
    patch=[(p,n,w,A)]
    for k in range(2):
        poly=np.array(g["cores"][k]);L=poly[1,0]-poly[0,0]
        ref,tri,_=patches(lin(0,1,h/L),lin(-1,1,h/4),lin(-1,1,h/5))
        p,n,w=face_data(component_xyz(g,k,np.zeros(26),ref),tri)
        s,u,v=ref[tri].mean(1).T
        b=bernstein(s)
        A=np.column_stack((n[:,0]*(1-s),n[:,0]*s,*[t[:,None]*b for t in (n[:,1],n[:,2],n[:,1]*u,n[:,2]*v)]))
        patch.append((p,n,w,sp.csr_matrix(A)))
    ref,tri,_=patches(*[lin(-1,1,2*h/z) for z in DIMS])
    p,n,w=face_data(ref*DIMS/2+c,tri)
    A=np.c_[n,np.cross(p-c,n)]
    patch.append((p,n,w,sp.csr_matrix(A)))
    return patch

def metric(name):
    import scipy.linalg as la
    blocks=[]
    for i,(p,n,w,B) in enumerate(metric_data(name)):
        M=(B.T@B.multiply(w[:,None])).toarray()
        # Ridge suppresses near-null directions without removing coefficients.
        blocks.append(M+np.eye(len(M))*[4.,6.,6.,1.][i])
    return la.block_diag(*blocks)

def displacement(name,d):
    return [B@x for x,(_,_,_,B) in zip(np.split(d,[931,957,983]),metric_data(name))]
