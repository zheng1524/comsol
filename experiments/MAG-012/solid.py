"""Piecewise affine implicit solids on a common lattice. Split each cube into 6 ordered tets."""
from common import *
from numba import njit
from scipy import ndimage as nd
from scipy.spatial import cKDTree
from scipy.optimize import brentq

@njit(cache=True,nogil=True)
def simplex(p):
    ids=np.empty((len(p),4),np.int32);w=np.empty((len(p),4))
    for i in range(len(p)):
        base=0
        a,b,c=0.,0.,0.
        u,v,s=0,0,0
        for j in range(3):
            t=min(max((p[i,j]-LO[j])/H,0.),SH[j]-1.)
            m=min(int(t),SH[j]-2)
            base=base*SH[j]+m
            if j==0:a=t-m;u=SH[1]*SH[2]
            elif j==1:b=t-m;v=SH[2]
            else:c=t-m;s=1
        if a<b:a,b=b,a;u,v=v,u
        if a<c:a,c=c,a;u,s=s,u
        if b<c:b,c=c,b;v,s=s,v
        ids[i,0]=base;ids[i,1]=base+u;ids[i,2]=base+u+v;ids[i,3]=base+u+v+s
        w[i,0]=1.-a;w[i,1]=a-b;w[i,2]=b-c;w[i,3]=c
    return ids,w

def interp(f,p=None,iw=None):
    if iw is None:iw=simplex(np.ascontiguousarray(p,dtype=float))
    ids,w=iw
    return np.einsum('ij,ij->i',f.ravel()[ids],w)

def transpose(iw,g):
    ids,w=iw
    return np.bincount(ids.ravel(),(w*g[:,None]).ravel(),len(XYZ)).reshape(SH)

@njit(cache=True,inline='always')
def cut(a,b,c,d):
    if a<b:a,b=b,a
    if c<d:c,d=d,c
    if a<c:a,c=c,a
    if b<d:b,d=d,b
    if b<c:b,c=c,b
    if a<=0:return 0.
    if d>=0:return 1.
    if b<=0:return a**3/((a-b)*(a-c)*(a-d))
    if c>=0:return 1.+d**3/((a-d)*(b-d)*(c-d))
    return ((a*b)**2-(c+d)*a*b*(a+b)+c*d*(a*a+a*b+b*b))/((a-c)*(a-d)*(b-c)*(b-d))

@njit(cache=True,nogil=True)
def volume(f,shift=0.):
    total=0.
    for i in range(f.shape[0]-1):
        for j in range(f.shape[1]-1):
            for k in range(f.shape[2]-1):
                a=f[i,j,k]+shift;b=f[i+1,j,k]+shift
                c=f[i,j+1,k]+shift;d=f[i,j,k+1]+shift
                e=f[i+1,j+1,k]+shift;l=f[i+1,j,k+1]+shift
                m=f[i,j+1,k+1]+shift;n=f[i+1,j+1,k+1]+shift
                if max(a,b,c,d,e,l,m,n)<=0:continue
                if min(a,b,c,d,e,l,m,n)>=0:total+=6.;continue
                total+=cut(a,b,e,n)+cut(a,c,e,n)+cut(a,b,l,n)+cut(a,d,l,n)+cut(a,c,m,n)+cut(a,d,m,n)
    return total*H**3/6

def edge(f,extra=False):
    """Interpolated axis crossings. Also sample face and space diagonals for clearance."""
    pts=[]
    dirs=[(1,0,0),(0,1,0),(0,0,1)]
    if extra:dirs+= [(1,1,0),(0,1,1),(1,0,1),(1,1,1)]
    for a in dirs:
        low=f[tuple(slice(None,-j or None) for j in a)]
        high=f[tuple(slice(j,None) for j in a)]
        ix=np.nonzero((low>0)!=(high>0))
        t=low[ix]/(low[ix]-high[ix])
        pts.append(np.array(ix).T+t[:,None]*np.array(a))
    return np.vstack(pts)*H+LO

def window(f,c,shift=0.,n=20):
    # Vertical straight pull from bay underside. Midpoint quadrature in the aperture.
    xz=grid([(np.arange(n)+.5)*w/n-w/2+b for b,w in zip(c[[0,2]],PORT)])
    p=np.zeros((len(xz),3));p[:,[0,2]]=xz
    hi=np.full(len(p),c[1]-2.);lo=np.full(len(p),LO[1])
    for _ in range(17):
        p[:,1]=(hi+lo)*.5
        good=interp(f,p)+shift>=0
        hi[good]=p[good,1];lo[~good]=p[~good,1]
    depth=c[1]-2.-hi
    return 48*depth.mean(),depth.min()

