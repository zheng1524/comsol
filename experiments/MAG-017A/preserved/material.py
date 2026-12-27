"""Fixed Q1 reference grid, five phases without a cutout."""
from solid import *
from geometry import rigid,VQ,rotation
from scipy.special import expit,softmax
from scipy.optimize import brentq
RATE=4.5/S['smooth_mm']

def housing(p,d):
    a,b=rigid(p,d)
    u,v=expit(-RATE*a),expit(-RATE*b)
    return np.c_[u,(1-u)*v]

def phase(phi,box):
    e=expit(RATE*phi[:,0])
    mix=softmax(RATE*np.column_stack([np.zeros(len(e)),phi[:,1:]]),axis=1)
    soft=e*(1-box.sum(1))
    return np.column_stack([soft[:,None]*mix,e[:,None]*box]),e,mix

class Grid:
    def __init__(self,d,mu,fields,goal,tilt=0.):
        self.mu=float(mu);level='nominal'
        self.design=d;self.level=level
        self.fields=fields
        self.c=c=np.array(d['Q'])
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
        box=housing(P,d)
        w,e,mix=phase(phi,box)
        assert np.min(w)>-1e-10 and w.sum(1).max()<1+1e-12
        V=w.reshape(len(cells),len(t),-1).sum(1)*self.dv
        # Empty tail: do not integrate essentially massless background. Keep grid origin fixed.
        active=V[:,:-2].sum(1)>h.prod()*1.e-6
        self.dead_volume=V[~active,:-2].sum()
        self.index=np.flatnonzero(active)
        self.ids=np.unique(cells[active])
        self.cells=np.searchsorted(self.ids,cells[active])
        self.nodes=allnodes[self.ids]
        # MAG-017A: retain the active set of the original screening grid.
        # As in MAG-016, calibrate quadrature to each design's hard volumes.
        self.uncorrected=V[active].sum(0)
        sample=np.repeat(active,len(t))
        def correct(v,weight,target):
            z=brentq(lambda q: (weight@expit(RATE*(v+q)))*self.dv-target,-.6,.6,xtol=1.e-12)
            return expit(RATE*(v+z)),z
        ph=phi[sample]
        e0,hs=correct(ph[:,0],np.ones(len(ph)),13200+VQ.sum())
        bat,pcb=rigid(P[sample],d)
        b,bh=correct(-bat,e0,VQ[0])
        pcb_frac,ch=correct(-pcb,e0*(1-b),VQ[1])
        shell=e0*(1-b)*(1-pcb_frac)
        q=np.zeros(2)
        for _ in range(12):
            m=softmax(RATE*np.c_[np.zeros(len(ph)),ph[:,1:]+q],axis=1)
            v=m[:,1:]
            vol=shell@v*self.dv
            if max(abs(vol-goal))<1.e-7:break
            q-=np.linalg.solve(RATE*(np.diag(vol)-v.T@(v*shell[:,None])*self.dv),vol-goal)
        assert max(abs(vol-goal))<1.e-6
        self.offsets=np.r_[hs,q,bh,ch]
        w[sample]=np.column_stack([shell[:,None]*m,e0*b,e0*(1-b)*pcb_frac])
        e[sample],mix[sample],box[sample]=e0,m,np.c_[b,(1-b)*pcb_frac]
        assert w.min()>-1.e-10 and w.sum(1).max()<1+1.e-12
        self.V=w[sample].reshape(-1,len(t),5).sum(1)*self.dv
        self.P=P[sample];self.iw=tuple(v[sample] for v in iw)
        self.E=e[sample];self.mix=mix[sample]
        self.box=box[sample]
        self.W=np.ascontiguousarray((w[sample,:-2].sum(1)*self.dv).reshape(-1,len(t)))
        self.rho=np.array(S['rho_kg_m3'])/1000
        self.G=np.array(S['E_Pa'])*.001/(2*(1+S['nu']))
        self.eta=S['eta_Pa_s']
        a=np.deg2rad(d['angles'][:len(self.fields)-1])
        self.M=S['M_A_m']*.001*np.c_[np.cos(a),np.sin(a)]
        gel,cores,b=self.V[:,0],self.V[:,1:-2],self.V[:,-2:]
        vm=cores.sum(1)
        self.prop=np.c_[self.G[0]*gel+self.G[1]*vm,self.eta*(gel+vm),cores@self.M]
        self.mass=self.scatter(self.rho[0]*gel+self.rho[1]*vm)
        assert self.mass.min()>0
        self.mb=np.array(S['rigid_mg'])
        self.Is=np.array([self.mb[0]*np.array([(75+2.5**2)/12,12.5,(75+2.5**2)/12]),
                          self.mb[1]*(np.sum(DIM**2)-DIM**2)/12])
        self.nb=np.stack([self.scatter(u) for u in b.T])*(self.mb/VQ)[:,None]
        self.bond=S['bond_k']*self.mass*self.nb/(self.mass+self.nb)
        self.local=self.nodes[None]-c[:,None]
        self.offset=np.array([0.,S['floor_offset_mm'],0.])
        th=np.deg2rad(tilt);co=np.cos(th);si=np.sin(th)
        self.rotation=R=np.array([[1.,0.,0.],[0.,co,-si],[0.,si,co]])
        self.x0=self.nodes@R.T+self.offset
        self.R0=np.array([np.vstack((u@R.T+self.offset,np.zeros((2,3)),R)) for u in c])
        rot=rotation(d)
        self.local[0]=self.local[0]@rot
        self.R0[0,3:]=R@rot
        self.total=self.mass.sum()+self.mb.sum()
    def scatter(self,a):return np.bincount(self.cells.ravel(),np.repeat(a/8,8),len(self.nodes))
    def info(self):
        v=self.V.sum(0)
        return dict(level=self.level,active=len(self.cells),nodes=len(self.mass),min_mass=self.mass.min(),
                 omitted_mm3=self.dead_volume,mg=self.total,volumes=v,gel_error=v[0]-10400,
                 core_error=v[1:-2].sum()-2800,integral_moment_Am2=self.prop[:,2:].sum(0)*1e-6)
