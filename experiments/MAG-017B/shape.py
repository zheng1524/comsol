"""Independent nodal charts, one fixed-volume constraint per surface. Shapes in mm."""
from pullback import *
from surface import area_samples,surface_displacement
from itertools import permutations
def inner(a,b):return np.sum(a*b)
@njit(cache=True)
def derivative(t):
    # Differentiate only intersected tetrahedra. No perturbation of dynamics.
    h0=2.e-7
    g=np.empty_like(t)
    for i in range(len(t)):
        v=t[i].copy()
        for j in range(4):
            f=v[j];v[j]=f+h0
            u=cut(v[0],v[1],v[2],v[3])
            v[j]=f-h0
            w=cut(v[0],v[1],v[2],v[3])
            v[j]=f
            g[i,j]=(u-w)*H**3/(12*h0)
    return g

def volume_normal(f):
    u,v,w=SH
    h=np.array([v*w,w,1])
    i=np.arange(f.size,dtype='i4').reshape(SH)[:-1,:-1,:-1].ravel()
    lo=f.ravel()[i].copy();hi=lo.copy()
    for k in corner[1:]@h:
        a=f.ravel()[i+k]
        lo=np.minimum(lo,a);hi=np.maximum(hi,a)
    starts=i[(hi>=0)&(lo<=0)]
    ids=np.concatenate([starts[:,None]+np.r_[0,np.cumsum(p)] for p in permutations(h)])
    t=f.ravel()[ids]
    mask=(t.min(1)<=0)&(t.max(1)>=0)
    return np.bincount(ids[mask].ravel(),derivative(t[mask]).ravel(),minlength=f.size).reshape(SH)

def signed_distance_factor(f):
    return np.sqrt(sum(x*x for x in np.gradient(f,H))).clip(.25,1.5)

def blur(v):return nd.gaussian_filter(v,2./H,mode='constant',truncate=3.5)

class Chart:
    def __init__(self,k,f,raw):
        self.k=k;self.f=f
        self.base=volume(f)
        p,w=area_samples(f);self.p=p;self.area=w;self.iw=simplex(p)
        # a = additive PL level changes, separate for every surface and lattice site.
        m=signed_distance_factor(f)
        self.norm=interp(m,iw=self.iw)
        self.lift=m*np.clip((2.25-abs(f))/.85,0,1)
        if k==0:
            self.lift*=np.clip((Y[None,:,None]-BASE)/1.5,0,1)
        self.vol=volume_normal(f)
        self.den=inner(self.vol,self.lift)
        assert self.den>0
        self.g=self.covector(raw)
        # Positive kernel on the surface with density compensation on both sides.
        density=blur(transpose(self.iw,w))
        self.kern=self.lift/np.sqrt(density.clip(.035))
        self.step=self.smooth(self.g)
        self.linear=self.trace(self.step)
        self.speed=np.sqrt(w@(self.linear**2)/w.sum())
        self.info=dict(part=k,active=int(np.count_nonzero(self.lift)),total_samples=len(w),area_mm2=w.sum(),
            normal_derivative=self.den,gradient_norm=np.linalg.norm(self.g),rms=self.speed,ascent=inner(self.g,self.step),
            linear_volume=inner(self.step,self.vol))
        assert self.info['ascent']>=-1e-12
    def trace(self,z):return interp(z,iw=self.iw)/self.norm
    def covector(self,z):return z-self.vol*(inner(z,self.lift)/self.den)
    def smooth(self,z):
        t=self.kern*blur(self.kern*z)
        return t-self.lift*(inner(self.vol,t)/self.den)
    def repair(self,t):
        f=self.f
        if not t:return f,dict(level=0)
        raw=f+self.step*t
        def shape(c):return demould(raw+self.lift*c)
        c=brentq(lambda x:volume(shape(x))-self.base,-.4,.4,xtol=2.e-12)
        new=shape(c)
        err=volume(new)-self.base
        assert abs(err)<2.e-6
        if self.k==0:np.testing.assert_array_equal(new[:,Y<=BASE],f[:,Y<=BASE])
        return new,dict(level=c,demould_peak=abs(new-(raw+self.lift*c)).max(),pre_volume=volume(raw)-self.base,volume_error=err)
    def measure(self,q):
        v=surface_displacement(self.f,q,self.p)
        r,y=area_samples(q);u=surface_displacement(q,self.f,r)
        def centroid(sign):
            w=self.area*np.maximum(sign*v,0)
            return w@self.p/max(1e-24,w.sum())
        return dict(grow_center=centroid(1),shrink_center=centroid(-1),area=self.area.sum(),rms=np.sqrt((self.area@v**2+y@u**2)/(self.area.sum()+y.sum())),
                    peak=max(abs(v).max(),abs(u).max()),added_mm3=volume(np.maximum(q,self.f))-self.base,
                    lost_mm3=self.base-volume(np.minimum(q,self.f)),
                    grow=self.p[v.argmax()],grow_mm=v.max(),shrink=self.p[v.argmin()],shrink_mm=v.min())
