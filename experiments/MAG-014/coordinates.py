"""Unlabelled geometry, controls and adjoint in the MAG-013 area metric."""
from shape import *
from observations import load_input,digest_fields
OLD=ROOT.parent/'MAG-013'
C=OUT/'discovery'
SRC='3163_019';A=SRC+'_A';TGT='3163_037'
def unitvec(a):
    assert np.linalg.norm(a)>1e-13
    return a/np.linalg.norm(a)
def sha(a):return hashlib.sha256(np.ascontiguousarray(a,dtype='<f8').tobytes()).hexdigest()
def filehash(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def record(p,x):
    if p.exists():raise FileExistsError(p)
    put(p,dict(x,at=now()))
def basis(f,c,chosen):
    b=make_basis(f,c,chosen)
    g=np.maximum(0,abs(X[:,None]-b.c[0])-3);h=np.maximum(0,abs(Z[None,:]-b.c[2])-4)
    w=np.clip((np.hypot(g,h)[:,None,:]-.5),0,1)
    b.guard*=w
    for k,(i,z) in b.weights.items():
        if not i:b.weights[k]=(i,z*w)
    return b
class Space:
    def __init__(self,obs,body=True):
        self.f=obs['material'];self.mask=obs['chosen'];self.z=obs['rigid']
        b=self.b=basis(self.f,self.z['Q'][1],self.mask)
        self.delta=volume_fields(b)
        self.keys=[k for k in b.weights if not (body and k.startswith('core'))]
        vol={k:b.pull(k,self.delta[b.weights[k][0]]) for k in self.keys}
        self.W={k:np.sqrt(x+(5 if k.startswith('core') else 8)) for k,x in vol.items()}
        self.N=np.stack([unitvec(self.vec({k:(int(k.startswith('core'))==j)*x/self.W[k] for k,x in vol.items()})) for j in range(1 if body else 2)])
    def vec(self,d):return np.concatenate([d[k].ravel() for k in self.keys])
    def P(self,v):return v-self.N.T@(self.N@v)
    def controls(self,v):
        i=0;d={}
        for k,w in self.W.items():
            d[k]=v[i:i+w.size].reshape(w.shape)/w;i+=w.size
        assert i==len(v)
        return d
    def move(self,v):return self.b.move(self.controls(self.P(v)))[0]
    def L(self,v):return self.delta[0]*self.move(v)
    def pull(self,w):return self.field([self.delta[0]*w])
    def field(self,d):return self.P(self.vec({k:self.b.pull(k,d[self.b.weights[k][0]])/self.W[k] for k in self.keys}))
    def signature(self):return dict(hashes=digest_fields(self.f),keys=self.keys,weights=sha(self.vec(self.W)),normal=sha(self.N),mask=sha(self.mask))
def observations(tag):return load_input(tag)
def history(o):
    sig=o['signals']
    return sig['node_normal_load'].reshape(4,40,-1)
def lift(o,a):
    sig=o['signals'];n=sig['body_grid_n']
    q=np.zeros((n+1).prod());q[sig['node_ids']]=a
    loc=[(x-x[0])*k/(x[-1]-x[0]) for x,k in zip(AX,n)]
    return nd.map_coordinates(q.reshape(tuple(n+1)),np.array(np.meshgrid(*loc,indexing='ij')),order=1,prefilter=False,mode='nearest')
def dictionary(o,b,U,cycles=slice(None)):
    a=history(o)[cycles].mean(0)
    return np.stack([b.pull(lift(o,v@a)) for v in U],axis=1)
def predictor(o,b,mdl,cycles=slice(None)):
    features=mdl['U']@history(o)[cycles].mean(0)
    w=lift(o,(mdl['a']/mdl['scale'])@features)
    v=b.pull(w);u=unitvec(v)
    assert abs(v@u-np.sum(w*b.L(u)))<1e-9
    return u,w,features
