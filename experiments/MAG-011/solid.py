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
    hi=np.full(len(p),c[1]-3.25);lo=np.full(len(p),LO[1])
    for _ in range(17):
        p[:,1]=(hi+lo)*.5
        good=interp(f,p)+shift>=0
        hi[good]=p[good,1];lo[~good]=p[~good,1]
    depth=c[1]-3.25-hi
    return 48*depth.mean(),depth.min()

def amounts(fields,c):
    return np.array([volume(fields[0])-DIM.prod()-window(fields[0],c)[0],
                     sum(volume(f) for f in fields[1:])])

def box_points(c):
    a=[np.linspace(-h/2,h/2,int(h/.4)+2) for h in DIM]
    return np.vstack([grid([[-h/2,h/2] if i==j else a[i] for i,h in enumerate(DIM)]) for j in range(3)])+c

def inspect(fields,c,strict=False):
    c=np.array(c)
    rec=dict(feasible=False)
    def reject(reason):
        rec['reason']=reason
        return rec
    f=fields[0]
    w,depth=window(f,c,n=36 if strict else 16)
    v=np.array([volume(a) for a in fields[1:]])
    gel=volume(f)-DIM.prod()-w-v.sum()
    rec.update(gel=gel,cores=v,window=w,port_depth=depth)
    if min(v)<350-1.e-5:return reject('core_volume')
    if abs(gel-10400)>52 or abs(v.sum()-2800)>14:return reject('volume')
    masks=[a>0 for a in fields]
    if any(not m.any() for m in masks):return reject('empty')
    if any(nd.label(m)[1]!=1 for m in masks):return reject('disconnected')
    if any(np.any(np.diff(m.astype('i1'),axis=2).clip(0).sum(2)>1) for m in masks):return reject('z_undercut')
    p=edge(f,strict)
    widths=np.ptp(p,axis=0)
    rec.update(spans=widths,lower=p.min(0),upper=p.max(0))
    if widths[0]<90 or np.any(p.min(0)<[-1e-6,-1e-6,-12.000001]) or np.any(p.max(0)>[100.000001,18.000001,12.000001]):return reject('domain')
    if depth<1.:return reject('window')
    # Every inserted component must be inside the filled body. The port is removed separately.
    b,t=case_mask(XYZ,c)
    b=b.reshape(SH);t=t.reshape(SH)
    if np.any((b|np.logical_or.reduce(masks[1:]))&~masks[0]):return reject('outside')
    if np.any(sum(np.asarray(a,dtype='i1') for a in [b|t,*masks[1:]])>1):return reject('collision')
    if nd.label(masks[0]&~(b|t|np.logical_or.reduce(masks[1:])))[1]!=1:return reject('gel_split')
    if nd.label(~masks[0]|t)[1]!=1:return reject('trapped_void')
    on_port=(abs(X-c[0])<3)[:,None]&(abs(Z-c[2])<4)[None,:]
    if np.any(((np.diff(masks[0].astype('i1'),axis=1)>0).sum(1)>1)&on_port):return reject('window')
    body=cKDTree(p)
    # Euclidean surface-to-surface gaps, independent of X ordering.
    gaps=[body.query(box_points(c))[0].min()]
    pieces=[]
    for a in fields[1:]:
        surf=edge(a,strict)
        d=abs(surf-c)-DIM/2
        dc=np.linalg.norm(np.maximum(d,0),axis=1).min()
        dp=np.linalg.norm(np.maximum(np.c_[abs(surf[:,0]-c[0])-3,surf[:,1]-c[1]+3.25,abs(surf[:,2]-c[2])-4],0),axis=1).min()
        gaps.extend([body.query(surf)[0].min(),min(dc,dp)])
        gaps.extend(tree.query(surf)[0].min() for tree in pieces)
        pieces.append(cKDTree(surf))
    rec.update(gaps=gaps,min_gap=min(gaps))
    # Sampling reserve for edge to closest triangle interior.
    if min(gaps)<(1.045 if strict else 1.085):return reject('cover_or_bridge')
    thick=[]
    for mask in masks:
        sl=nd.find_objects(mask.astype('i1'))[0]
        d=nd.distance_transform_edt(np.pad(mask[sl],1))*H
        eroded=d>=1.5
        ids,n=nd.label(eroded)
        if not n:return reject('thin')
        sizes=np.sort(np.bincount(ids.ravel())[1:])
        thick.append([d.max(),n,int(sizes[:-1].sum())])
        if n>1 and sizes[-2]>6:return reject('neck')
    rec.update(thickness=thick,feasible=True,reason='ok')
    return rec
