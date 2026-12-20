"""Reference dimensions mm, volumes mm³. No COMSOL calls."""
import math
from functools import lru_cache
import numpy as np
from scipy.interpolate import BSpline, PPoly
from scipy.spatial import cKDTree
from scipy.special import softmax

M = 61900.
V0 = {1:[96],2:[48,48],3:[24,48,24]}
X0 = {1:[12],2:[7,17],3:[4,12,20]}
G0 = {1:[4,4],2:[3,2,3],3:[2,2,2,2]}
# Ordered IDs 1 silicone (including the outer layers), 2 battery, 3 PCB, 4..6 cores
RHO = np.array([1070.,2350.,1800.,2500.,2500.,2500.])
P = BSpline([0]*4+[.25,.5,.75]+[1]*4, [1,1,0,-1,0,1,1],3)
MEAN = P.integrate(0,1)
PP = PPoly.from_spline(P)
EXT = PP.derivative().roots(extrapolate=False)
DEN = max(abs(P(np.r_[0,EXT[np.isfinite(EXT)],1])-MEAN))
BKN = np.array([0,2.5,6,12,18,21.5,24.])
def q(x): return (P(np.asarray(x)/24)-MEAN)/DEN
def f(r):
    r=np.clip(r,-1,1)
    return (1-r*r)**2*(1-7*r*r)
def quad(knots):
    a,b=np.polynomial.legendre.leggauss(14)
    x=np.unique(knots)
    return (x[:-1,None]+(1+a)*np.diff(x)[:,None]/2).ravel(),(np.diff(x)[:,None]*b/2).ravel()
bx,bw=quad(BKN)
def shape(z,x):
    x=np.asarray(x)
    w=4.5+.4*z[2]*q(x)
    b=.24*((1+z[1])*np.maximum(1-x/2.5,0)**3+(1-z[1])*np.maximum(1-(24-x)/2.5,0)**3)
    ww=4.5+.4*z[2]*q(bx)
    hc=(675-.65*z[0]*(bw@(ww*q(bx))))/(bw@ww)
    return b,b+hc+.65*z[0]*q(x),w

def helm(n):
    h=np.zeros((n,n-1))
    for j in range(1,n):
        h[:j,j-1]=1
        h[j,j-1]=-j
        h[:,j-1]/=math.sqrt(j*(j+1))
    return h
def alloc(w,u):
    w=np.asarray(w,float)
    return softmax(np.log(w/w.sum())+1.5*helm(len(w))@u)
def inverse(w,target):
    return helm(len(w)).T@np.log(np.array(target)/np.array(w))/1.5
def zero(k): return dict(b=[0.]*(4+3*k),n=[0]*k)
def alt(k): return [12*(j%2) for j in range(k)]
def gaps(x,L):
    x,L=np.asarray(x),np.asarray(L)
    return np.r_[x-L/2,24]-np.r_[0,x+L/2]
def min_g(k): return np.array([.5]+[1.2]*(k-1)+[.5])
def snap(x,step): return np.ceil(np.asarray(x)/step-.5-1e-11)*step
def counts(N,V):
    # Separable convex integer objective. At tied marginal cost increment last index.
    n=np.full(len(V),math.ceil(N*18/96))
    for i in range(N-sum(n)):
        margin=np.round(2*(n-N*np.array(V)/96)+1,11)
        n[len(V)-1-np.argmin(margin[::-1])]+=1
    return n
def design(center,projection=False,ref=False):
    n=np.array(center['n']); k=len(n); b=np.asarray(center['b'],float)
    if k not in V0 or b.size!=4+3*k or not np.all(np.abs(b)<=1+1e-12) or np.any(n%1):
        raise ValueError('latent bounds')
    n=n.astype(int)%24
    z,p,y,v=np.split(b,[5,5+k,5+2*k])
    z=z.copy()
    V=18+(96-18*k)*alloc(np.array(V0[k])-18,v)
    a=1+.08*z[3]
    if projection:
        N=int(np.clip(snap(160*a,4),148,172))
        a=N/160
        z[3]=(a-1)/.08
        V=96*counts(N,V0[k] if ref else V)/N
    L=V*a/6
    g=min_g(k)
    g=g+(24-16*a-g.sum())*alloc(np.array(G0[k])-g,p)
    x=np.cumsum(g[:-1]+L)-L/2
    Y=4.35+.3*y
    if projection:
        x=np.array(X0[k],float) if ref else snap(x,.1)
        Y=np.full(k,4.35) if ref else snap(Y,.05)
    return dict(k=k,z=z.tolist(),a=float(a),x=x.tolist(),y=Y.tolist(),V=V.tolist(),L=L.tolist(),
                gaps=gaps(x,L).tolist(),n=n.tolist())
def vectors(d):
    t=np.array(d['n'])*np.pi/12
    return M*np.round(np.c_[np.cos(t),np.sin(t)],15)
def limits(d,i,x):
    h=(1+.2*d['z'][4]*f(x-d['x'][i]))/d['a']
    return d['y'][i]-h,d['y'][i]+h
def parts(d):
    yield 2,3.,6.,lambda x:(0*x+.65,0*x+2.65)
    yield 3,18.5,20.5,lambda x:(0*x+.65,0*x+1.65)
    for i,(x,l) in enumerate(zip(d['x'],d['L'])):
        yield 4+i,x-l/2,x+l/2,lambda t,i=i:limits(d,i,t)
def section(x,w,lo,hi,width):
    a=w*(hi-lo)*width
    y=(hi+lo)/2
    return np.array([a.sum(),a@x,a@y,a@(x*x),a@(y*y+(hi-lo)**2/12),a@(0*x+width**2/12),a@(x*y)])
def reference(d,strip=False):
    b,t,w=shape(d['z'],bx)
    body=section(bx,bw,b,t,w)
    pcs=[]
    for j,l,r,fn in parts(d):
        mid=(l+r)/2
        x,g=quad([l,mid-1,mid+1,r])
        pcs.append(section(x,g,*fn(x),3.))
    a=np.vstack([body-np.sum(pcs,axis=0),pcs])
    if strip: a[:3]=0
    weights=RHO[:len(a)]/1000
    mass=weights@a
    X,Y=mass[1:3]/mass[0]
    xx,yy,zz,xy=mass[3:]-mass[0]*np.array([X*X,Y*Y,0,X*Y])
    m=np.array(d['V'])[:,None]*vectors(d)*1e-9
    net=m.sum(axis=0)
    mag=np.linalg.norm(net)
    centers=a[:,1:3]/np.where(a[:,:1]>0,a[:,:1],1)
    return dict(volume=a[:,0].tolist(),centroids=centers.tolist(),mg=mass[0],cm=[X,Y],
        inertia_mg_mm2=[yy+zz,xx+zz,xx+yy,-xy],mag_cm=(a[3:,1:3].sum(axis=0)/96).tolist(),
        moment=m.tolist(),net=net.tolist(),ratio=mag/(96e-9*M),
        net_deg=None if mag<1e-14 else math.degrees(math.atan2(net[1],net[0]))%360)

# Distances in xy to the top/bottom and between embedded extrusions, in xz to
# the sides. Equal z and common height can be selected for the minimizers.
def grid(l,r):
    return np.linspace(l,r,int(np.ceil((r-l)/.01))+1)
def near(a,b):
    dist,idx=cKDTree(b).query(a)
    i=int(np.argmin(dist))
    return [float(dist[i]),a[i].tolist(),b[idx[i]].tolist()]
def clearances(d):
    x=grid(0,24)
    bot,top,w=shape(d['z'],x)
    result={}
    embedded={}
    for j,l,r,fn in parts(d):
        t=grid(l,r); u,v=fn(t)
        lo,hi=np.c_[t,u],np.c_[t,v]
        u0,v0=fn(np.array([l,r]))
        # Side edges explicitly included in cross-part distances.
        edges=[np.c_[np.full(len(a),p),a] for p,a in zip((l,r),map(grid,u0,v0))]
        embedded[j]=np.vstack([lo,hi,*edges])
        bb,tt,_=shape(d['z'],t)
        if min(min(u-bb),min(tt-v))<0: raise ValueError('outside body')
        result[f'{j}-bottom']=near(lo,np.c_[x,bot])
        result[f'{j}-top']=near(hi,np.c_[x,top])
        result[f'{j}-ends']=[min(l,24-r),l,r]
        side=np.hypot(np.maximum(0,np.maximum(l-x,x-r)),w/2-1.5)
        ii=np.argmin(side)
        result[f'{j}-Z']=[float(side[ii]),[np.clip(x[ii],l,r),1.5],[x[ii],w[ii]/2]]
    for j,a in embedded.items():
        for k,b in embedded.items():
            if j<k: result[f'{j}-{k}']=near(a,b)
    # For separated convex/curved faces the nearest sampled pair overestimates
    # by O(ds²/d) + curvature*s²/8, with endpoints included. Refine close calls.
    from scipy.optimize import minimize
    pc={j:(l,r,fn) for j,l,r,fn in parts(d)}
    for key,row in result.items():
        i,t=key.split('-'); i=int(i)
        if t=='ends': continue
        l,r,fn=pc[i]
        def dist(a):
            p,q0=a
            if t=='Z': return (p-q0)**2+(shape(d['z'],q0)[2]/2-1.5)**2
            if t in ('bottom','top'):
                index=int(t=='top')
                return (p-q0)**2+(fn(p)[index]-shape(d['z'],q0)[index])**2
            lo,hi=fn(p)
            u,v=pc[int(t)][2](q0)
            return (p-q0)**2+max(0,lo-v,u-hi)**2
        bounds=[(l,r),pc[int(t)][:2] if t.isdigit() else (0.,24.)]
        res=minimize(dist,[row[1][0],row[2][0]],bounds=bounds,method='L-BFGS-B',tol=1e-13)
        if res.fun<=row[0]**2+1e-12:
            p,q0=res.x
            if t=='Z': pair=[[p,1.5],[q0,shape(d['z'],q0)[2]/2]]
            elif t in ('bottom','top'):
                idx=int(t=='top')
                pair=[[p,fn(p)[idx]],[q0,shape(d['z'],q0)[idx]]]
            else:
                lo,hi=fn(p); u,v=pc[int(t)][2](q0)
                pair=[[p,np.clip(u,lo,hi)],[q0,np.clip(lo,u,v)]]
            result[key]=[math.sqrt(max(0,res.fun)),*pair]
    return result

def inspect(d):
    if min(np.array(d['gaps'])-min_g(d['k'])) < -1e-10: raise ValueError('gap')
    if min(d['V'])<18-1e-10 or min(d['L'])<2.76-1e-10 or max(d['L'])>17.28+1e-10: raise ValueError('stops')
    h=2/d['a']*(1+min(-.2*d['z'][4]*32/49,.2*d['z'][4]))
    if h<1.2: raise ValueError('thin')
    c=clearances(d)
    key=min(c,key=lambda x:c[x][0])
    if c[key][0]<.5-1e-9: raise ValueError('clearance '+key+' %.6f'%c[key][0])
    ref=reference(d)
    if not np.allclose(ref['volume'],[555,18,6,*d['V']],rtol=1e-11) or abs(ref['mg']-886.95)>1e-8:
        raise ValueError('conservation')
    return dict(closest=key,cover=c[key][0],erosion=c[key][0]-.2,h_min=h,distances=c,
                bridge=min(d['gaps'][1:-1],default=None),flat=(min(d['L'])-2)/2)
