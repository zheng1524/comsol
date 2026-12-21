"""Smooth integration and design pullbacks. Independent of accepted boundary checks."""
from pathlib import Path
import json,os
import numpy as np
from scipy.special import expit
from scipy.spatial.transform import Rotation
from scipy.spatial import cKDTree
from scipy.sparse import csr_matrix

ROOT=Path(__file__).resolve().parent
S=json.loads((ROOT/'settings.json').read_text())
OUT=ROOT/os.getenv('MAG009_OUT','study')
CACHE=ROOT/'scratch'
KEYS=('body','plus','minus','pose')
CFG=json.loads((ROOT/'inputs/config_007.json').read_text(encoding='utf8'))
SEEDS={s['name']:s['geometry'] for s in
       json.loads((ROOT/'inputs/starts.json').read_text(encoding='utf8'))['seeds']}
DIMS=np.asarray(CFG['module_xyz_mm'],float)
PORT=np.asarray(CFG['aperture_xz_mm'],float)

def rows(g):
    return np.vstack((g['arms'][0],g['arms'][2])).astype(float)

def centers(g):
    a=rows(g)
    mid=[.5*(a[0,0]+a[-1,0]),.5*(min(a[:,1])+max(a[:,2])),0.]
    return (np.indices((19,7,7)).reshape(3,-1).T-[9,3,3])*3.+mid

def zero(g):
    return {key:np.zeros(size) for key,size in zip(KEYS,(len(centers(g)),26,26,6))}

def envelope0(p,g):
    r=rows(g)
    x,y,z=p.T
    lo,hi,width=[np.interp(x,r[:,0],col) for col in r[:,1:].T]
    return np.stack((x-r[0,0],r[-1,0]-x,y-lo,hi-y,width*.5-abs(z))).min(0)

def kernel(p,g):
    # Sparsity is fixed by reference coordinates, independent of design.
    d=cKDTree(p).sparse_distance_matrix(cKDTree(centers(g)),6.,output_type='coo_matrix')
    t=np.minimum(d.data/6.,1.)
    return csr_matrix(((1-t)**4*(4*t+1),(d.row,d.col)),shape=d.shape)

def bernstein(s):
    return np.column_stack([v*s**j*(1.-s)**(5-j) for j,v in enumerate((1,5,10,10,5,1))])

def parts(x):
    return dict(zip(KEYS,np.split(x,[931,957,983])))
def flat(q):
    return np.concatenate([q[k] for k in KEYS])
def put(path,obj):
    path.parent.mkdir(exist_ok=True,parents=True)
    def native(v):
        if isinstance(v,np.ndarray):return v.tolist()
        if isinstance(v,np.generic):return v.item()
        raise TypeError(type(v))
    p=path.with_suffix('.part')
    p.write_text(json.dumps(obj,default=native,ensure_ascii=False,indent=1,allow_nan=False)+'\n',
                 encoding='utf8',newline='\n')
    p.replace(path)
def read(path):
    return json.loads(path.read_text(encoding='utf8'))

def skew(a):
    x,y,z=a
    return np.array([[0,-z,y],[z,0,-x],[-y,x,0]])
def rot(v):
    # exp(v+dv) = exp(v) exp(J_right dv) to first order
    w=skew(v)
    t=np.linalg.norm(v)
    a,b=(.5-t*t/24,1/6-t*t/120) if t<1e-4 else ((1-np.cos(t))/t**2,(t-np.sin(t))/t**3)
    Q=Rotation.from_rotvec(v).as_matrix()
    jr=np.eye(3)-a*w+b*w@w
    return Q,np.stack([Q@skew(d) for d in jr.T])
def bay(g,pose):
    return np.r_[g['bay'],0.]+[9,3.25,0]+pose[:3],*rot(pose[3:])

def mmc(g,k,q,s):
    poly=np.array(g['cores'][k])
    a,b=poly[:2,0]+q[:2]
    yl=(1-s)*poly[0,1]+s*poly[1,1]
    yu=(1-s)*poly[3,1]+s*poly[2,1]
    h=bernstein(s)@q[2:].reshape(4,6).T
    h[:,0]+=(yl+yu)/2
    h[:,2]+=(yu-yl)/2
    h[:,3]+=5.
    return a,b,h

def gate(x):
    # logistic transition. Smooth everywhere, including nearly empty elements.
    return expit(x*(4.5/S['smooth_mm']))
RATE=4.5/S['smooth_mm']
def core_field(X,g,k,q,deriv=False):
    x,y,z=X.T
    poly=np.array(g['cores'][k])
    a,b=poly[:2,0]+q[:2]
    u=(x-a)/(b-a)
    s=u.clip(0,1)
    _,_,sec=mmc(g,k,q,s)
    cy,cz,hy,hz=sec.T
    w=gate(np.column_stack((x-a,b-x,hy+y-cy,hy-y+cy,hz+z-cz,hz-z+cz)))
    val=w.prod(1)
    if not deriv:return val
    r=(1-w)*(RATE*val)[:,None]
    dc=np.stack((r[:,3]-r[:,2],r[:,5]-r[:,4],r[:,2]+r[:,3],r[:,4]+r[:,5]),1)
    B=bernstein(s)
    D=np.stack([v*np.maximum(1-s,0)**(4-i)*s**i for i,v in enumerate([1.,4.,6.,4.,1.])],1)
    slope=5*D@np.diff(q[2:].reshape(4,6),axis=1).T
    dy=poly[1,1]-poly[0,1]
    dt=poly[2,1]-poly[3,1]
    slope[:,0]+=(dy+dt)/2
    slope[:,2]+=(dt-dy)/2
    ds=(dc*slope).sum(1)*((u>0)&(u<1))/(b-a)
    return np.column_stack((-r[:,0]-(1-s)*ds,r[:,1]-s*ds,(dc[:,:,None]*B[:,None,:]).reshape(len(s),24)))

def housing(X,g,q,deriv=False):
    c,R,dR=bay(g,q)
    d=X-c
    xyz=d@R
    a,b=gate(DIMS/2+xyz),gate(DIMS/2-xyz)
    w=(a*b).prod(1)
    px=xyz[:,[0,2]]
    h,l=gate(PORT/2+px),gate(PORT/2-px)
    roof=gate(-DIMS[1]/2-xyz[:,1])
    t=(h*l).prod(1)*roof
    if not deriv:return w,t
    bw=RATE*w[:,None]*(b-a)
    bt=RATE*t[:,None]*np.column_stack((l[:,0]-h[:,0],roof-1,l[:,1]-h[:,1]))
    def chain(b):
        return np.column_stack((-b@R.T,*[((d@M)*b).sum(1) for M in dR]))
    return chain(bw),chain(bt)

def blend(f):
    # Stick breaking: fractions of gel, positive & negative magnetic composite,
    # package and void. Aperture starts at the box underside. Its Y gate
    # complements the box gate, so both share a transition rather than a gap.
    e,p,m,b,t=f
    s=e*(1-b-t)
    return np.stack([s*(1-p)*(1-m),s*p,s*(1-p)*m,e*b],1)

def raw_vjp(f,w):
    e,p,m,b,t=f
    g,a,c,u=w.T
    h=(1-m)*g+m*c
    r=(1-p)*h+p*a
    s=e*(1-b-t)
    return np.stack([(1-b-t)*r+b*u,s*(a-h),s*(1-p)*(c-g),e*(u-r),-e*r])

def xyzgrid(axes):
    return np.stack(np.meshgrid(*axes,indexing='ij'),axis=-1).reshape(-1,3)

class Grid:
    def __init__(self,name,level='nominal'):
        g=self.g=SEEDS[name]
        self.name,self.level=name,level
        n=np.array(S[level])
        a=rows(g)
        lo=np.r_[-.95,a[:,1].min()-1.05,-8.75]
        hi=np.r_[a[-1,0]+.95,a[:,2].max()+1.05,8.75]
        h=self.h=(hi-lo)/n
        X=self.nodes=xyzgrid([np.linspace(u,v,k+1) for u,v,k in zip(lo,hi,n)])
        corner=xyzgrid([np.arange(2)]*3)
        stride=np.r_[(n[1]+1)*(n[2]+1),n[2]+1,1]
        base=xyzgrid([np.arange(k) for k in n])@stride
        self.cells=base[:,None]+(corner@stride)[None,:]
        # Local sample rows, ordered by Y for contact.
        npt=np.array(S['quadrature'])
        t=xyzgrid([(np.arange(k)+.5)/k for k in npt])
        t=t[np.argsort(t[:,1],kind='stable')]
        self.N=np.prod(np.where(corner[None],t[:,None,:],1-t[:,None,:]),axis=2)
        self.dv=h.prod()/len(t)
        self.grad=(corner-.5)/h/2
        self.lever=(corner-.5)*h
        self.np=len(t)
        self.P=(X[base,None,:]+t[None]*h).reshape(-1,3)
        self.e0=envelope0(self.P,g)
        self.K=kernel(self.P,g)
        self.ystart=-lo[1]+.20
        self.offset=np.array([0.,self.ystart,0.])

    def fields(self,q):
        return gate(self.e0+self.K@q['body']),core_field(self.P,self.g,0,q['plus']),core_field(self.P,self.g,1,q['minus']),*housing(self.P,self.g,q['pose'])

    def design(self,q):
        self.q=q
        self.f=self.fields(q)
        w=blend(self.f)
        assert w.min()>-2e-12 and w.sum(1).max()<1.00000001
        w*=self.dv
        V=self.V=w.reshape(len(self.cells),self.np,4).sum(1)
        self.W=np.ascontiguousarray(w[:,:3].sum(1).reshape(len(V),-1))
        self.rho=np.array(CFG['rho_kg_m3'])/1000
        self.G=np.array(CFG['E_Pa'])*.001/(2*(1+CFG['nu']))
        self.eta=CFG['eta_Pa_s']*.001*1000 # Pa s = kPa ms
        # Units mg, mm, ms. Sum of phase volumes integrated on fixed samples.
        self.M=CFG['M_A_m']*.001
        g,p,m,b=V.T
        mc=self.rho[0]*g+self.rho[1]*(p+m)
        self.prop=np.c_[self.G[0]*g+self.G[1]*(p+m),self.eta*(g+p+m),self.M*(p-m)]
        # Rigid mass and inertia use the analytic box. The diffuse box fraction
        # is used for exclusion and bond shape functions only, never double-counted.
        self.mass=self.scatter(mc)
        self.mb=CFG['mass_mg']
        self.Is=self.mb*(np.sum(DIMS**2)-DIMS**2)/12
        self.nb=self.scatter(b)*(self.mb/np.prod(DIMS))
        self.bond=S['bond_k']*self.mass*self.nb/(self.mass+self.nb)
        c,self.Q,self.dQ=bay(self.g,q['pose'])
        self.local=(self.nodes-c)@self.Q
        self.R0=np.vstack((c+self.offset,np.zeros((2,3)),self.Q))
        self.x0=self.nodes+self.offset
        self.hg=S['hourglass']*6/np.sum(self.h**2)
        self.total=self.mass.sum()+self.mb
        return self
    def scatter(self,a):
        return np.bincount(self.cells.ravel(),np.repeat(a/8,8),len(self.nodes))
    def pullback(self,adj):
        dm,dk,dl,dpr,dw,dR=adj
        den=self.mass+self.nb
        dm=dm+dk*S['bond_k']*(self.nb/den)**2
        db=dk*S['bond_k']*(self.mass/den)**2*(self.mb/np.prod(DIMS))
        dc=dm[self.cells].mean(1)
        g,e,h=dpr.T
        c=dc*self.rho[1]+g*self.G[1]+e*self.eta
        dv=np.c_[dc*self.rho[0]+g*self.G[0]+e*self.eta,c+h*self.M,c-h*self.M,db[self.cells].mean(1)]
        wc=np.repeat(dv,self.np,axis=0)
        wc[:,:3]+=dw.reshape(-1,1)
        grad=raw_vjp(self.f,wc*self.dv)
        q=self.q
        phi=grad[0]*RATE*self.f[0]*(1-self.f[0])
        b=self.K.T@phi
        cores=[core_field(self.P,self.g,k,q[key],True).T@grad[k+1] for k,key in enumerate(('plus','minus'))]
        dbox,dt=housing(self.P,self.g,q['pose'],True)
        pose=dbox.T@grad[3]+dt.T@grad[4]
        pose[:3]+=dR[0]-self.Q@dl.sum(0)
        c=bay(self.g,q['pose'])[0]
        pose[3:]+=np.einsum('aij,ij->a',self.dQ,dR[3:]+(self.nodes-c).T@dl)
        return np.concatenate([b,*cores,pose])
    def info(self):
        v=self.V.sum(0)
        return dict(cells=len(self.cells),quadrature=len(self.P),lumped_min=self.mass.min(),
            volume_mm3=v,gel_delta=v[0]-4680,mag_delta=v[1]+v[2]-1404,
            mg=self.total,delta_mg=self.total-9726,box_mask_error_mm3=v[3]-np.prod(DIMS),
            true_box_mm3=np.prod(DIMS))

if __name__=='__main__':
    for name in ('U0','H12p'):
        for level in ('nominal','dense'):
            model=Grid(name,level)
            print(name,level,model.design(zero(model.g)).info(),flush=True)
            del model
