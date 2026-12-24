"""Control velocities on current implicit surfaces. Positive increments add material."""
from geometry import *
from functools import lru_cache

@lru_cache(None)
def cardinal(j,h):
    x=AX[j]
    centers=np.arange(x[0]-h,x[-1]+2*h,h)
    t=abs(x[:,None]-centers)/h
    m=((2-t).clip(0)**3-4*(1-t).clip(0)**3)/6
    np.testing.assert_allclose(m.sum(1),1.,atol=1.e-10)
    return m

def matrices(name):
    if name=='local':return (cardinal(0,6),cardinal(2,6))
    if name.startswith('core'):return tuple(cardinal(j,3) for j in range(3))
    return (cardinal(0,4),cardinal(1,4))

def tensor(q,mats):
    for i,M in enumerate(mats):
        q=np.moveaxis(np.tensordot(M,q,axes=(1,i)),0,i)
    return q

def deriv(f):return np.gradient(f,H)
def norm(f):return np.sqrt(sum(a*a for a in deriv(f))).clip(.2,1.8)
def patch_mask(a,c):
    assert a['first']==160
    p=a['patch'][:-1].reshape(4,40,17,4)
    w=a['mass'].sum()+sum(S['rigid_mg'])
    q=p.sum((2,3))>=w*.00981*.01
    total=(p*q[:,:,None,None]).sum(1)
    shares=total/np.maximum(total.sum((1,2)),1.e-10)[:,None,None]
    sel=(shares[-2:].min(0)>=S['patch_min_fraction'])
    xx=np.linspace(0,100,35)[1::2,None];zz=np.arange(-9,12,6)[None,:]
    sel&=~((abs(xx-c[0])<4.5)&(abs(zz-c[2])<5.5))
    return dict(share=shares,chosen=sel,coverage=shares[:,sel].sum(1),flight=(~q).mean(1))
def mask_map(sel,c):
    a=np.zeros((len(X),len(Z)))
    if sel is None:return a
    for i,j in zip(*np.nonzero(sel)):
        dx=np.maximum(0,abs(X-(i+.5)*100/17)-50/17)
        dz=np.maximum(0,abs(Z-(j+.5)*6+12)-3)
        u=np.clip(1-np.hypot(dx[:,None],dz[None,:])/5,0,1)
        a=np.maximum(a,u*u*(3-2*u))
    clear=np.hypot(np.maximum(0,abs(X[:,None]-c[0])-3),np.maximum(0,abs(Z[None,:]-c[2])-4))
    d=np.clip((clear-.8)/2,0,1)
    return a*d*d*(3-2*d)

class Basis:
    def __init__(self,fields,c,sel):
        self.fields=fields;self.c=c;self.sel=sel
        self.mask=mask_map(sel,c)
        gx,gy,gz=deriv(fields[0])
        gn=np.sqrt(gx**2+gy**2+gz**2).clip(.2,1.8)
        # First down-facing crossing on a single-valued ray only.
        below=fields[0]>0
        count=(np.diff(below.astype('i1'),axis=1)>0).sum(1)
        bottom=Y[below.argmax(1)]
        w=self.mask[:,None,:]*(count==1)[:,None,:]*np.clip((gy/gn-.45)/.4,0,1)
        w*=np.clip((2.5-abs(Y[None,:,None]-bottom[:,None,:]))/1.25,0,1)
        w*=~((abs(X[:,None,None]-c[0])<9.3)&(abs(Z[None,None,:]-c[2])<6.8)&(Y[None,:,None]>c[1]-3.))
        self.w=w
        # Normal displacements on section and side share the current geometry.
        self.weights={'section':(0,(1-w)*np.hypot(gx,gy).clip(0,1.6)),
                      'width':(0,(1-w)*abs(gz).clip(0,1.6))}
        for i,f in enumerate(fields[1:],1):self.weights['core'+str(i)]=(i,norm(f))
        if np.any(w>.01):self.weights['local']=(0,w*gy.clip(0))
    def lift(self,name,a):
        u=tensor(np.array(a),matrices(name))
        if name=='local':return u[:,None,:]
        if name.startswith('core'):return u
        return u[:,:,None]
    def pull(self,name,g):
        i,u=self.weights[name]
        a=g*u
        if name=='local':a=a.sum(1)
        elif i==0:a=a.sum(2)
        return tensor(a,[b.T for b in matrices(name)])
    def move(self,q):
        out=[np.zeros_like(a) for a in self.fields]
        for key,v in q.items():
            j,w=self.weights[key]
            out[j]+=w*self.lift(key,v)
        return out

def demould(f):
    # Smallest majorant whose superlevel sets are single intervals on each Z ray.
    return np.minimum(np.maximum.accumulate(f,axis=2),np.maximum.accumulate(f[:,:,::-1],axis=2)[:,:,::-1])

def volume_fields(b):
    out=[]
    for i,f in enumerate(b.fields):
        t=np.clip(f/.72,-1,1)
        delta=H**3*(1+np.cos(np.pi*t))/1.44
        if not i:
            p=rigid(XYZ,[np.zeros(3),b.c])[2]<0
            delta[p.reshape(SH)]=0.
        out.append(delta)
    return out

def surface_displacement(f,new,p):
    # Newton projection onto the new piecewise affine zero set using the current tetra gradient.
    q=p.copy()
    for _ in range(6):
        ij=simplex(np.ascontiguousarray(q))
        val=interp(new,iw=ij)
        if max(abs(val))<2e-7:break
        delta=np.diff(new.ravel()[ij[0]],axis=1)/H
        axes=np.diff(ij[0],axis=1)
        grad=np.column_stack([np.sum(delta*(axes==s),axis=1) for s in (SH[1]*SH[2],SH[2],1)])
        q-=grad*(val/np.maximum(np.sum(grad*grad,1),.05))[:,None]
    return np.linalg.norm(q-p,axis=1)*np.sign(interp(new,p))

def movement(fields,trial):
    rows=[]
    for f,new in zip(fields,trial):
        p=edge(f)
        u=surface_displacement(f,new,p)
        r=edge(new)
        v=surface_displacement(new,f,r)
        both=np.r_[abs(u),abs(v)]
        grad=np.stack([interp(t,p) for t in deriv(f)],axis=1)
        side=np.where(abs(grad[:,1])>=np.max(abs(grad[:,[0,2]]),1),np.where(grad[:,1]>0,0,1),2)
        share=np.bincount(side,abs(u),minlength=3)
        rows.append(dict(peak=both.max(),p95=np.percentile(both,95),rms=np.sqrt(np.mean(both**2)),
                         share=share/max(share.sum(),1e-12)))
    return rows

def make_basis(f,c,selected):
    b=Basis(f,np.asarray(c),np.asarray(selected,dtype=bool))
    # Freeze the actual clipping planes, leave hardware, ports and magnetic axes fixed.
    wall=np.minimum(np.minimum(X,100-X)[:,None,None],np.minimum(Y,18-Y)[None,:,None])
    b.guard=np.minimum(wall,12-abs(Z)).clip(0,1)
    # An old union field can be almost zero near a *different* component.
    # Confine each continuous correction and its volume shift to its own interface.
    b.near=[np.clip(2.5-H*nd.distance_transform_edt(a<=0),0,1) for a in f[1:]]
    for k,(i,w) in b.weights.items():
        if i==0:b.weights[k]=(i,w*b.guard)
        else:b.weights[k]=(i,w*b.near[i-1])
    return b

def apply(b,q,repair=None):
    arr=b.move(q);t=[x+a for x,a in zip(b.fields,arr)]
    # A volume correction has zero displacement on the fixed domain boundary.
    def one_interval(a):
        # 011 single-filament Z envelope, restricted to newly interrupted positive rays.
        filled=demould(a)
        return np.where((a<=0)&(filled>0),filled,a)
    if repair is None:
        def shell(s):
            a=one_interval(t[0]+s*b.guard)
            return volume(a)-window(a,b.c,n=36)[0]-VQ.sum()-13200
        s=brentq(shell,-.5,.5,xtol=1e-9)
        u=brentq(lambda z:sum(volume(one_interval(a+z*w)) for a,w in zip(t[1:],b.near))-2800,-.5,.5,xtol=1e-9)
        repair=[s,u]
    return [one_interval(t[0]+repair[0]*b.guard),*[one_interval(a+repair[1]*w) for a,w in zip(t[1:],b.near)]],repair

