"""Fixed Q1 reference grid, symmetric phase fractions and material adjoint."""
from solid import *
from seed import base
from scipy.special import expit,softmax
RATE=4.5/S['smooth_mm']

def fields_of(d):
    f=base(d['spec'])
    if d['steps']:
        from shape import apply_step
        for u in d['steps']:f=apply_step(f,u)
    return f

def housing(p,c):
    a=p-c
    b=(expit(RATE*(DIM/2-a))*expit(RATE*(DIM/2+a))).prod(1)
    xz=a[:,[0,2]]
    t=(expit(RATE*(PORT/2-xz))*expit(RATE*(PORT/2+xz))).prod(1)*expit(-RATE*(a[:,1]+3.25))
    return b,t

def phase(phi,box,port):
    e=expit(RATE*phi[:,0])
    mix=softmax(RATE*np.column_stack([np.zeros(len(e)),phi[:,1:]]),axis=1)
    soft=e*(1-box-port)
    w=np.column_stack([soft[:,None]*mix,e*box])
    return w,e,mix

class Grid:
    def __init__(self,d,level='nominal',fields=None):
        self.design=d;self.level=level
        self.fields=fields_of(d) if fields is None else fields
        self.c=c=np.array(d['spec']['bay'])
        n=self.n=np.array(S[level])
        h=self.h=(HI-LO)/n
        allnodes=grid([np.linspace(u,v,k+1) for u,v,k in zip(LO,HI,n)])
        corner=grid([np.arange(2)]*3)
        stride=np.r_[(n[1]+1)*(n[2]+1),n[2]+1,1]
        bi=grid([np.arange(k) for k in n])@stride
        cells=bi[:,None]+(corner@stride)[None,:]
        t=grid([(np.arange(k)+.5)/k for k in S['quadrature']])
        t=t[np.argsort(t[:,1],kind='stable')]
        self.N=np.prod(np.where(corner[None],t[:,None,:],1-t[:,None,:]),axis=2)
        self.dv=h.prod()/len(t)
        self.grad=(corner-.5)/h/2
        self.lever=(corner-.5)*h
        self.hg=S['hourglass']*6/np.sum(h*h)
        self.np=len(t)
        P=(allnodes[bi,None]+t[None]*h).reshape(-1,3)
        iw=simplex(P)
        phi=np.stack([interp(f,iw=iw) for f in self.fields],axis=1)
        box,port=housing(P,c)
        w,e,mix=phase(phi,box,port)
        assert np.min(w)>-1e-10 and w.sum(1).max()<1+1e-12
        V=w.reshape(len(cells),len(t),-1).sum(1)*self.dv
        # Empty tail: do not integrate essentially massless background. Keep grid origin fixed.
        active=V[:,:-1].sum(1)>h.prod()*1.e-6
        self.dead_volume=V[~active,:-1].sum()
        self.index=np.flatnonzero(active)
        self.ids=np.unique(cells[active])
        self.cells=np.searchsorted(self.ids,cells[active])
        self.nodes=allnodes[self.ids]
        self.V=V[active]
        sample=np.repeat(active,len(t))
        self.P=P[sample];self.iw=tuple(v[sample] for v in iw)
        self.E=e[sample];self.mix=mix[sample]
        self.box=box[sample];self.port=port[sample]
        self.W=np.ascontiguousarray((w[sample,:-1].sum(1)*self.dv).reshape(-1,len(t)))
        self.rho=np.array(S['rho_kg_m3'])/1000
        self.G=np.array(S['E_Pa'])*.001/(2*(1+S['nu']))
        self.eta=S['eta_Pa_s']
        a=np.deg2rad(d['angles'])
        self.M=S['M_A_m']*.001*np.c_[np.cos(a),np.sin(a)]
        gel,cores,b=self.V[:,0],self.V[:,1:-1],self.V[:,-1]
        vm=cores.sum(1)
        self.prop=np.c_[self.G[0]*gel+self.G[1]*vm,self.eta*(gel+vm),cores@self.M]
        self.mass=self.scatter(self.rho[0]*gel+self.rho[1]*vm)
        assert self.mass.min()>0
        self.mb=float(S['bay_mg'])
        self.Is=self.mb*(np.sum(DIM**2)-DIM**2)/12
        self.nb=self.scatter(b)*(self.mb/np.prod(DIM))
        self.bond=S['bond_k']*self.mass*self.nb/(self.mass+self.nb)
        self.local=self.nodes-c
        self.offset=np.array([0.,S['floor_offset_mm'],0.])
        self.R0=np.vstack((c+self.offset,np.zeros((2,3)),np.eye(3)))
        self.x0=self.nodes+self.offset
        self.total=self.mass.sum()+self.mb
    def scatter(self,a):return np.bincount(self.cells.ravel(),np.repeat(a/8,8),len(self.nodes))
    def info(self):
        v=self.V.sum(0)
        return dict(level=self.level,active=len(self.cells),nodes=len(self.mass),min_mass=self.mass.min(),
                 omitted_mm3=self.dead_volume,mg=self.total,volumes=v,gel_error=v[0]-10400,
                 core_error=v[1:-1].sum()-2800,integral_moment_Am2=self.prop[:,2:].sum(0)*1e-6)
    def pullback(self,adj):
        dm,dk,dl,dpr,dw,dR=adj
        den=self.mass+self.nb
        dm=dm+dk*S['bond_k']*(self.nb/den)**2
        db=dk*S['bond_k']*(self.mass/den)**2*(self.mb/np.prod(DIM))
        dc=dm[self.cells].mean(1)
        g,eta=dpr[:,:2].T
        gel=dc*self.rho[0]+g*self.G[0]+eta*self.eta
        core=dc*self.rho[1]+g*self.G[1]+eta*self.eta
        value=np.c_[gel,core[:,None]+dpr[:,2:]@self.M.T]
        value=np.repeat(value,self.np,axis=0)
        mean=np.einsum('ij,ij->i',value,self.mix)
        soft=1-self.box-self.port
        b=np.repeat(db[self.cells].mean(1),self.np)
        common=(mean+dw.ravel())*soft+b*self.box
        de=common*RATE*self.E*(1-self.E)*self.dv
        # Contact sees the sum of soft phases, so its direct derivative cancels within the mixture.
        dc=(value[:,1:]-mean[:,None])*self.mix[:,1:]*(RATE*self.dv*soft*self.E)[:,None]
        return [transpose(self.iw,x) for x in [de,*dc.T]]
