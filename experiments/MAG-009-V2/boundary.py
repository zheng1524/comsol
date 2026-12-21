"""Hard geometry: map the six reference faces to phi=0 without an isovalue grid.
Volumes use closed oriented triangles and a separate ray integral for the port.
"""
from functools import lru_cache
import numpy as np
from numba import njit
from scipy.optimize import minimize
from mapping import SEEDS, DIMS, PORT, mmc, bay, rows, centers, kernel, zero, parts, xyzgrid

@njit(cache=True)
def eval_rbf(p,o,a):
    v=np.empty(len(p))
    for t in range(len(p)):
        x=(p[t,0]-o[0])/3
        y=(p[t,1]-o[1])/3
        z=(p[t,2]-o[2])/3
        s=0.
        for i in range(max(0,int(np.floor(x))-1),min(19,int(np.floor(x))+3)):
            for j in range(max(0,int(np.floor(y))-1),min(7,int(np.floor(y))+3)):
                q=(i-x)**2+(j-y)**2
                if q>=4:continue
                for k in range(max(0,int(np.floor(z))-1),min(7,int(np.floor(z))+3)):
                    d=q+(k-z)**2
                    if d<4:
                        r=np.sqrt(d)/2
                        s+=a[(7*i+j)*7+k]*(1-r)**4*(1+4*r)
        v[t]=s
    return v

def skin(g,ref,a):
    # Coordinates: original x, two cross-section fractions in [-1,1].
    # Shift endpoints, keeping the inner interpolation knots fixed.
    arr=rows(g)
    b,t,w=arr[:,1:].T
    X=arr[:,0]
    x0,u,v=ref.T
    scale=np.interp(x0,X,np.r_[-1,np.zeros(len(X)-2),1])
    origin=centers(g)[0]
    res=np.zeros(len(x0))
    for i in range(18):
        x=x0+scale*res
        y=(1-u)*.5*np.interp(x,X,b)+(1+u)*.5*np.interp(x,X,t)+u*res
        z=v*(.5*np.interp(x,X,w)+res)
        p=np.column_stack((x,y,z))
        update=eval_rbf(p,origin,a)
        if abs(update-res).max()<3e-11:return p
        res=update
    raise ValueError('face map did not converge')

def lin(a,b,h):
    return np.linspace(a,b,max(2,int(np.ceil((b-a)/h)))+1)

def patches(x,y,z):
    pts=[];tri=[];faces=[];start=0
    for j,(a,b,c,flip) in enumerate([(x,[-1],z,False),(x,[1],z,True),(x,y,[-1],True),
                                    (x,y,[1],False),([x[0]],y,z,True),([x[-1]],y,z,False)]):
        p=xyzgrid([a,b,c]); pts.append(p)
        faces.extend([j]*len(p))
        idx=np.arange(len(p)).reshape([len(v) for v in (a,b,c) if len(v)>1])+start
        rect=np.stack([idx[:-1,:-1],idx[1:,:-1],idx[1:,1:],idx[:-1,1:]],-1).reshape(-1,4)
        u=rect[:,[[0,1,2],[2,3,0]]].reshape(-1,3)
        tri.append(u[:,::-1] if flip else u)
        start+=len(p)
    return np.vstack(pts),np.vstack(tri),np.array(faces)
@lru_cache(8)
def refskin(name,h):
    a=rows(SEEDS[name])
    x=np.concatenate([lin(i,j,h)[:-1] for i,j in zip(a[:-1,0],a[1:,0])]+[a[-1:,0]])
    return patches(x,lin(-1,1,h/6.5),lin(-1,1,h/8))
def component_xyz(g,k,q,p):
    s,u,v=p.T
    a,b,h=mmc(g,k,q,s)
    return np.column_stack((a+(b-a)*s,h[:,0]+u*h[:,2],h[:,1]+v*h[:,3]))

def window(g,q,n=10):
    t,w=np.polynomial.legendre.leggauss(n)
    c,Q,_=bay(g,q['pose'])
    local=xyzgrid([t*3,[-3.25],t*4])
    ray=Q[:,1]
    p=local@Q.T+c
    x,b=rows(g)[6:8,:2].T
    slope=np.diff(b)[0]/np.diff(x)[0]
    den=ray[1]-slope*ray[0]
    if den<.85:raise ValueError('port tilt')
    origin=centers(g)[0]
    t0=(p[:,1]-b[0]-slope*(p[:,0]-x[0]))/den
    depth=t0
    for i in range(15):
        surface=p-depth[:,None]*ray
        new=t0+eval_rbf(surface,origin,q['body'])/den
        if abs(new-depth).max()<1e-11:break
        depth=new
    if depth.min()<1 or surface[:,0].min()<=x[0] or surface[:,0].max()>=x[1]:
        raise ValueError('port outside bridge')
    return 12*np.outer(w,w).ravel()@depth, surface,depth

def volume(p,tri):
    a,b,c=p[tri].transpose(1,0,2)
    return np.einsum('ij,ij->',a,np.cross(b,c))/6

nodes,weights=np.polynomial.legendre.leggauss(6)
def magnets(g,q):
    v=[]
    for k,key in enumerate(('plus','minus')):
        a,b,h=mmc(g,k,q[key],(nodes+1)*.5)
        v.append((b-a)*2*(weights@(h[:,2]*h[:,3])))
    return np.array(v)

def materials(name,q,h=.43):
    g=SEEDS[name]
    p,tri,_=refskin(name,h)
    env=volume(skin(g,p,q['body']),tri)
    vl=magnets(g,q)
    return np.array([env-window(g,q)[0]-np.prod(DIMS),vl.sum()])
TARGET=np.array([6084.,1404.])

@lru_cache(3)
def conservation(name):
    # Exact first variation at the origin, integrated on an independent mesh.
    # dV_env/dphi = dA / |grad phi0|. Subtract the aperture area / slope
    # factor using vertical rays, and differentiate its rigid transform.
    g=SEEDS[name]
    ref,tri,_=refskin(name,.31)
    q=zero(g)
    p=skin(g,ref,q['body'])
    v=p[tri]
    n=np.cross(v[:,1]-v[:,0],v[:,2]-v[:,0])/2
    weight=np.zeros(len(p))
    fixed=np.ptp(ref[tri],axis=1)<1e-10
    area=(abs(n)*fixed).sum(1)
    np.add.at(weight,tri.ravel(),np.repeat(area/3,3))
    _,port,_=window(g,q,16)
    _,w=np.polynomial.legendre.leggauss(16)
    C=np.zeros((2,989))
    C[0,:931]=kernel(p,g).T@weight-kernel(port,g).T@(12*np.outer(w,w).ravel())
    for i in range(6):
        d=np.zeros(6);d[i]=1e-5
        C[0,983+i]=(window(g,dict(q,pose=-d))[0]-window(g,dict(q,pose=d))[0])/2e-5
    for k,key in enumerate(('plus','minus')):
        for j in [0,1,*range(14,26)]:
            d=np.zeros(26);d[j]=1.e-4
            C[1,931+26*k+j]=(magnets(g,dict(q,**{key:d}))[k]-magnets(g,dict(q,**{key:-d}))[k])/2.e-4
    return C

def retract(name,x,h=.36,tol=3e-7):
    # Rank-two volume repair. No dependence of the external volume target on
    # individual core locations, sizes or allocations. Correct half-thicknesses only.
    C=conservation(name).copy()
    C[0,-6:]=0.
    C[1,:]=0.
    C[1,945:951]=1
    C[1,971:977]=1
    U=C/(C*conservation(name)).sum(1)[:,None]
    z=x.copy()
    for _ in range(8):
        er=materials(name,parts(z),h)-TARGET
        if abs(er).max()<tol:return z
        z-=er@U
    raise ValueError('volume correction failed')

def core_distance(p,g,k,q,witness=False):
    # Minimize distance to the swept rectangle, including flat end faces.
    poly=np.asarray(g['cores'][k])
    a,b=poly[:2,0]+q[:2]
    s=((p[:,0]-a)/(b-a)).clip(0,1)
    v=(poly[1:2,1]-poly[:1,1])[0]
    t=poly[2,1]-poly[3,1]
    coeff=q[2:].reshape(4,6)
    for j in range(8):
        _,_,sec=mmc(g,k,q,s)
        cy,cz,hy,hz=sec.T
        y,z=p[:,1]-cy,p[:,2]-cz
        dy=(abs(y)-hy).clip(0)
        dz=(abs(z)-hz).clip(0)
        P=np.stack([u*(1-s)**(4-i)*s**i for i,u in enumerate([1.,4.,6.,4.,1.])],1)
        D=P@(5*np.diff(coeff).T)
        sy=(D[:,0]+(t+v)/2)*np.sign(y)+D[:,2]+(t-v)/2
        sz=D[:,1]*np.sign(z)+D[:,3]
        ds=((p[:,0]-a-s*(b-a))*(b-a)+dy*sy+dz*sz)/((b-a)**2+sy**2*(dy>0)+sz**2*(dz>0))
        s=(s+ds).clip(0,1)
    if witness:
        return s,np.c_[p[:,0]-a-s*(b-a),np.sign(y)*dy,np.sign(z)*dz]
    return np.sqrt((p[:,0]-a-s*(b-a))**2+dy**2+dz**2)

def distance(p,g,q,k):
    if k<2:return core_distance(p,g,k,q[('plus','minus')[k]])
    c,Q,_=bay(g,q['pose'])
    return np.linalg.norm((abs((p-c)@Q)-DIMS/2).clip(0),axis=1)

def closest(name,q,k,ref,face,p):
    # Regular samples initialize local bounded minimizations on all six faces.
    g=SEEDS[name]
    d=distance(p,g,q,k)
    best=d.min()
    for i in range(6):
        mask=np.flatnonzero(face==i)
        order=mask[np.argsort(d[mask])]
        done=[]
        for j in order[:45]:
            if d[j]>best+.055 or len(done)>=3:break
            if any(np.linalg.norm(p[j]-u)<1.3 for u in done):continue
            done.append(p[j])
            a=ref[j].copy()
            ix=[[0,2],[0,1],[1,2]][i//2]
            bounds=[(0,rows(g)[-1,0]),(-1,1),(-1,1)]
            def fn(v):
                a[ix]=v
                return distance(skin(g,a[None],q['body']),g,q,k)[0]
            opt=minimize(fn,a[ix],bounds=[bounds[t] for t in ix],method='L-BFGS-B',
                         options=dict(maxiter=25,ftol=1e-12,maxls=12))
            best=min(best,opt.fun)
    return best

def check(name,x,refine=True):
    g=SEEDS[name];q=parts(x)
    c,Q,_=bay(g,q['pose'])
    ref,tri,face=refskin(name,.33)
    p=skin(g,ref,q['body'])
    spans=np.ptp(p,axis=0)
    vals=magnets(g,q)
    ends=[];minth=[];mingap=[]
    for k,key in enumerate(['plus','minus']):
        s=q[key]
        pol=np.array(g['cores'][k])
        a,b=pol[:2,0]+s[:2]
        dim=s[2:].reshape(4,6)[2:]*2
        dim[0]+=np.linspace(pol[3,1]-pol[0,1],pol[2,1]-pol[1,1],6)
        dim[1]+=10
        # Convex hull of Bernstein control values gives conservative thicknesses.
        minth.append(min(b-a,dim.min()))
        ends.append([a,b])
        half=abs(Q[0])@(DIMS/2)
        mingap.append(max(a-c[0]-half,c[0]-half-b))
    ends.sort()
    core_gap=ends[1][0]-ends[0][1]
    if refine:
        gaps=[closest(name,q,k,ref,face,p) for k in range(3)]
    else:
        gaps=[min(distance(p,g,q,k)) for k in range(3)]
    # Sufficient derivative bound: neighboring control differences in each
    # direction, or a direct gradient sample bound on an offset lattice.
    origin=centers(g)[0]
    probe=xyzgrid([np.arange(-1,48,.95),np.arange(-1,15,.95),np.arange(-8.5,9,.95)])
    D=np.array([(eval_rbf(probe+.01*u,origin,q['body'])-eval_rbf(probe-.01*u,origin,q['body']))/.02
                for u in np.eye(3)])
    maxgrad=np.linalg.norm(D,axis=0).max()
    _,_,depth=window(g,q)
    # The design family is a small bijective perturbation of connected seed
    # solids. Check six single-valued sheets, inward inclusion and port rails.
    y=rows(g)
    rail=(np.min(y[6:8,3])-PORT[1])/2-abs(c[2])-11*np.linalg.norm(q["pose"][3:])-abs(q["body"]).max()*5
    extended=(abs(q['body']).max()<=.40 and abs(x[931:983]).max()<.45 and
              maxgrad<.32 and np.linalg.norm(q["pose"][3:])<.05 and np.linalg.norm(q["pose"][:3])<.45)
    ok=(min(gaps)>=1-1e-9 and min(mingap)>=1 and min(minth)>=.8 and min(vals)>=234 and max(vals)<=1170
        and core_gap>=2 and np.all(spans<=[50,16,16]) and extended and rail>=1 and min(depth)>=1)
    return dict(feasible=bool(ok),spans_mm=spans,cover_mm=gaps,core_distance_lb=core_gap,
        core_bay_bridge_lb=mingap,thickness_lb=minth,rail_lb=rail,aperture_depth_min=min(depth),
        gradient_sample_max=maxgrad,core_vol_mm3=vals,gel_mm3=materials(name,q,.36)[0]-vals.sum())
