"""A connected, material-fitted bilinear map with Q2 displacement nodes."""
import numpy as np
from geometry import shape,reference,vectors,f
def grid9(p):
    ny,nx,_=p.shape
    fine=np.empty((ny*2-1,nx*2-1,2))
    fine[::2,::2]=p
    fine[1::2,::2]=(p[1:]+p[:-1])/2
    fine[:,1::2]=(fine[:,2::2]+fine[:,:-1:2])/2
    return fine
def basis(t):
    return np.array([2*t*t-3*t+1,4*t*(1-t),2*t*t-t]), np.array([4*t-3,4-8*t,4*t-1])
def shape9(u,v):
    x,dx=basis(u); y,dy=basis(v)
    return np.array([np.outer(y,x),np.outer(y,dx),np.outer(dy,x)]).reshape(3,9)

def build(d,fine=False,strip=False):
    k=d['k']; z=d['z']; a=d['a']
    nxscale=1.5 if fine else 1
    def cnt(n): return int(np.ceil(n*nxscale))
    def steps(L): return cnt(max(1,np.ceil(L/1.18-1e-9)))
    if strip:
        u=np.linspace(4.,20.,steps(16)+1)
        p=np.stack(np.meshgrid(u,np.linspace(3.35,5.35,cnt(2)+1)),axis=-1)
        ids=np.full((cnt(2),len(u)-1),4)
    else:
        x=[0.]; vals=[]; tags=[]
        for i,(X,Y,L) in enumerate(zip(d['x'],d['y'],d['L'])):
            l=X-L/2; r=X+L/2
            n=steps(l-x[-1]); x.extend(np.linspace(x[-1],l,n+1)[1:]); tags.extend([1]*n)
            if abs(z[4])>1e-12:
                m=steps(L/2-1); j=cnt(4)
                layer=np.r_[np.linspace(l,X-1,m+1)[:-1],np.linspace(X-1,X+1,j+1),
                            np.linspace(X+1,r,m+1)[1:]]
                rr=layer-X
                # Symmetric piecewise linear fit, enforce exact area, keep end flats.
                h=f(rr)
                scale=np.maximum(0,1-rr**2)**2
                h-=scale*(np.trapezoid(h,layer)/np.trapezoid(scale,layer))
            else:
                layer=np.linspace(l,r,steps(L)+1)
                h=np.zeros_like(layer)
            h=(1+.2*z[4]*h)/a
            vals.extend(zip(layer,Y-h,Y+h))
            x.extend(layer[1:]); tags.extend([4+i]*(len(layer)-1))
        n=steps(24-x[-1]); x.extend(np.linspace(x[-1],24,n+1)[1:]); tags.extend([1]*n)
        x=np.asarray(x); tags=np.asarray(tags)
        xx,lo,hi=np.transpose(vals)
        lo,hi=np.interp(x,xx,lo),np.interp(x,xx,hi)
        # Two independent x maps on either side of the continuous glue layer.
        marks=np.array([0.,3.,6.,18.5,20.5,24.])
        pos=[int(np.argmin(abs(x-t))) for t in marks]
        if min(np.diff(pos))<1: raise ValueError('module x resolution')
        v=np.interp(np.arange(len(x)),pos,marks)
        b=shape(z,v)[0]; t=shape(z,x)[1]
        cap=np.interp(v,[0.,6.,18.5,24.],[2.65,2.65,1.65,1.65])
        contours=[np.c_[v,b],np.c_[v,v*0+.65],np.c_[v,cap],np.c_[x,lo],np.c_[x,hi],np.c_[x,t]]
        mod=np.ones(len(tags),int); mod[pos[1]:pos[2]]=2; mod[pos[3]:pos[4]]=3
        gel=np.ones_like(tags)
        rows=[contours[0]]; domains=[]
        for i,(n,idrow) in enumerate(zip([1,2,1,2,1],[gel,mod,gel,tags,gel])):
            for h in range(1,cnt(n)+1):
                rows.append(contours[i]+(contours[i+1]-contours[i])*(h/cnt(n)))
                domains.append(idrow)
        p=np.array(rows); ids=np.array(domains)
    ny,nx=ids.shape
    idx=np.arange(p.shape[0]*p.shape[1]).reshape(p.shape[:2])
    cells=np.stack([idx[:-1,:-1],idx[:-1,1:],idx[1:,:-1],idx[1:,1:]],axis=-1).reshape(-1,4)
    xy=grid9(p)
    nodes=np.arange(xy.size//2).reshape(xy.shape[:2])
    ids9=np.lib.stride_tricks.sliding_window_view(nodes,(3,3))[::2,::2].reshape(-1,9).copy()
    edges=np.concatenate([idx[0,:-1],idx[:-1,-1],idx[-1,:0:-1],idx[:0:-1,0]])
    edges=np.c_[edges,np.roll(edges,-1)]
    m=dict(points=p.reshape(-1,2),cells=cells,id=ids.ravel(),nodes=xy.reshape(-1,2),
           ids9=ids9,edges=edges,nx=nx,ny=ny,strip=strip,fine=fine)
    vtx=m['nodes'][ids9]
    dets=np.stack([np.linalg.det(shape9(u,w)[1:]@vtx) for u in (0,1) for w in (0,1)])
    m['minJac']=float(dets.min())
    if m['minJac']<1e-7: raise ValueError('quad folding')
    return m
def verify(d,vol,cm,mom,strip=False):
    r=reference(d,strip)
    v=np.array(r['volume']); use=v>0
    err=dict(volume_rel=max(abs(vol[use]/v[use]-1)),
             center_mm=max(np.linalg.norm((cm-np.asarray(r['centroids']))[use],axis=1)),
             vector_rel=max(np.linalg.norm(mom-r['moment'],axis=1)/np.linalg.norm(r['moment'],axis=1)),
             net_error=np.linalg.norm(mom.sum(axis=0)-r['net'])/.0059424)
    if err['volume_rel']>.005 or err['center_mm']>.015 or max(err['net_error'],err['vector_rel'])>.005:
        raise ValueError('readback '+str(err))
    return err
def integrate(d,m):
    from geometry import RHO
    g,w=np.polynomial.legendre.leggauss(5)
    pos=m['nodes'][m['ids9']]
    ids=m['id']
    nv=3+d['k']
    a=np.zeros((nv,3)); weights=np.zeros(len(m['nodes']))
    for i,u in enumerate((g+1)/2):
        for j,v in enumerate((g+1)/2):
            mat=shape9(u,v)
            xy=mat[0]@pos
            jac=np.linalg.det(mat[1:]@pos)*w[i]*w[j]/4
            width=3. if m['strip'] else shape(d['z'],xy[:,0])[2]
            embedded=np.where(ids==1,0.,3.)
            val=jac[:,None]*np.c_[np.ones(len(jac)),xy]
            a[0]+=((width-embedded)[:,None]*val).sum(axis=0)
            np.add.at(a,ids-1,embedded[:,None]*val)
            mass=jac*((width-embedded)*1070+embedded*RHO[ids-1])/1000
            np.add.at(weights,m['ids9'],mass[:,None]*mat[0])
    vol=a[:,0]; cm=a[:,1:]/np.where(vol[:,None]>0,vol[:,None],1)
    mom=vol[3:,None]*vectors(d)*1e-9
    err=verify(d,vol,cm,mom,m['strip'])
    return dict(volume=vol.tolist(),cm=cm.tolist(),moment=mom.tolist(),mg=weights.sum(),**err),weights
