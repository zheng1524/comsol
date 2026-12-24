"""Fast plane-strain surrogate. Collapse the actual 3D phase quadrature along Z.
Two planar inertial rigid motions. Independent rest starts for each friction value.
"""
from material import *
from mechanics import *
from account import *
from geometry import VQ

class Plane:
    def __init__(self,m):
        self.n=n=m.n[:2]
        self.h=h=m.h[:2]; self.mb=m.mb;self.c=m.c[:,:2]
        self.Is=m.Is[:,2].copy()
        self.total=m.total
        self.offset=m.offset[:2]
        self.q=grid([np.arange(2)]*2)
        ids,self.to=np.unique(m.ids//9,return_inverse=True)
        self.ids=ids
        self.nodes=grid([np.linspace(u,v,k+1) for u,v,k in zip(LO,HI,n)])[ids]
        self.x0=self.nodes+self.offset
        ind,j=np.unique(m.index//8,return_inverse=True)
        self.cells=np.searchsorted(ids,(ind+ind//n[1])[:,None]+[0,1,7,8])
        def collapse(x):
            a=np.zeros((len(ind),x.shape[1]))
            np.add.at(a,j,x)
            return a
        self.prop=collapse(m.prop)
        self.mass=np.bincount(self.to,weights=m.mass)
        self.nb=np.stack([np.bincount(self.to,weights=u) for u in m.nb])
        self.bond=S['bond_k']*self.nb*self.mass/(self.nb+self.mass)
        self.local=self.nodes[None]-self.c[:,None]
        self.grad=(self.q-.5)/h
        self.hg=S['hourglass']*4/(h@h)
        self.N=m.N[::6].reshape(-1,4,2).sum(2)
        self.W=collapse(m.W.reshape(len(m.W),48,6).sum(2))
        self.volume=m.V.sum(0)
        self.R0=np.zeros((2,6));self.R0[:,:2]=self.c+self.offset
        assert abs(self.mass.sum()+self.mb.sum()-m.total)<1e-8
        np.testing.assert_allclose(self.prop.sum(0),m.prop.sum(0),atol=1e-8)
        np.testing.assert_allclose(self.W.sum(),m.W.sum(),atol=1e-8)
    def arrays(self):
        return (self.x0,self.cells,self.grad,self.hg,self.N,self.W,self.prop,self.mass,self.bond,self.local,self.mb,self.Is,self.R0)

@njit(cache=True,nogil=True)
def planar(A,mu,steps,mode):
    x0,c,g,hg,N,W,pr,mass,K,local,mb,Is,r0=A
    x=x0.copy();v=np.zeros_like(x);f=v.copy();n=np.zeros(len(x));r=r0.copy()
    nt=steps//STRIDE+1
    hist=np.zeros((nt,len(x),2));rig=np.zeros((nt,2,6));pressure=np.zeros((nt,len(x)))
    stat=np.zeros((nt,6));stat[:,:2]=1.
    air=0.;stop=steps
    for k in range(steps+1):
        frame=k//STRIDE;record=k%STRIDE==0
        if record:
            hist[frame]=x;rig[frame]=r
        field,gravity=loads(k)
        if mode:field*=0.
        if mode==1:gravity=0.
        f.fill(0.);n.fill(0.)
        for l in range(len(c)):
            a=0.;b=0.;d=0.;e=0.;u=0.;w=0.;s=0.;t=0.
            hx=0.;hy=0.;hv=0.;hw=0.;floor=1e6
            for h in range(4):
                i=c[l,h];gx=g[h,0];gy=g[h,1]
                a+=x[i,0]*gx;b+=x[i,0]*gy;d+=x[i,1]*gx;e+=x[i,1]*gy
                u+=v[i,0]*gx;w+=v[i,0]*gy;s+=v[i,1]*gx;t+=v[i,1]*gy
                z=.25 if h==0 or h==3 else -.25
                hx+=z*x[i,0];hy+=z*x[i,1];hv+=z*v[i,0];hw+=z*v[i,1]
                floor=min(floor,x[i,1])
            J=a*e-b*d
            if not .15<J<4.:return hist,rig,pressure,stat,k+1,False
            stat[frame,0]=min(stat[frame,0],J);stat[frame,1]=max(stat[frame,1],J)
            G,eta,mx,my=pr[l,0],pr[l,1],pr[l,2],pr[l,3]
            co=G*(RATIO*math.log(J)-1.)/J
            U=2*(a*u+d*s);V=a*w+d*t+b*u+e*s;T2=2*(b*w+e*t)
            xx=G*a+co*e+eta*(a*U+b*V)-field[0]*mx
            xy=G*b-co*d+eta*(a*V+b*T2)-field[0]*my
            yx=G*d-co*b+eta*(d*U+e*V)-field[1]*mx
            yy=G*e+co*a+eta*(d*V+e*T2)-field[1]*my
            for h in range(4):
                i=c[l,h];gx=g[h,0];gy=g[h,1];z=hg if h==0 or h==3 else -hg
                f[i,0]-=gx*xx+gy*xy+z*(G*hx+eta*hv)
                f[i,1]-=gx*yx+gy*yy+z*(G*hy+eta*hw)
            if floor<EPS:
                for p in range(len(N)):
                    y=0.
                    for h in range(4):y+=N[p,h]*x[c[l,h],1]
                    if y<EPS:
                        normal=KW*W[l,p]*(EPS-y)**2
                        if W[l,p]>.5*3.1875*(20/6)/48:stat[frame,2]=max(stat[frame,2],-y)
                        for h in range(4):n[c[l,h]]+=normal*N[p,h]
        for j in range(2):
            co=math.cos(r[j,2]);si=math.sin(r[j,2]);fx=0.;fy=0.
            torque=ALPHA*(-si*field[0]+co*field[1])*(si*field[1]+co*field[0]) if j==0 else 0.
            for i in range(len(x)):
                if K[j,i]==0.:continue
                ax=co*local[j,i,0]-si*local[j,i,1]
                ay=si*local[j,i,0]+co*local[j,i,1]
                dx=x[i,0]-ax-r[j,0];dy=x[i,1]-ay-r[j,1]
                if K[j,i]>8.:stat[frame,3+j]=max(stat[frame,3+j],math.hypot(dx,dy))
                tx=K[j,i]*(dx+TAU*(v[i,0]-r[j,3]+ay*r[j,5]))
                ty=K[j,i]*(dy+TAU*(v[i,1]-r[j,4]-ax*r[j,5]))
                f[i,0]-=tx;f[i,1]-=ty;fx+=tx;fy+=ty;torque+=ax*ty-ay*tx
            r[j,3]+=DT*fx/mb[j];r[j,4]+=DT*(fy/mb[j]-gravity);r[j,5]+=DT*torque/Is[j]
            for h in range(3):r[j,h]+=DT*r[j,h+3]
        total=0.
        for i in range(len(x)):
            a=DT/mass[i]
            vx=v[i,0]+a*f[i,0];vy=v[i,1]+a*f[i,1]-DT*gravity
            imp,fac=friction(vx,vy,0.,a*n[i],mu)
            v[i,0]=vx*fac;v[i,1]=vy+imp
            if record:pressure[frame,i]=imp*mass[i]/DT
            total+=imp*mass[i]
            x[i,0]+=DT*v[i,0];x[i,1]+=DT*v[i,1]
        if k>=4*PER and k<steps:
            air=0. if total>1e-12 else air+DT
            stat[frame,5]=max(stat[frame,5],air)
    return hist,rig,pressure,stat,stop,True

def solve2(m,mu,steps=STEPS,mode=0):
    x,r,p,stats,n,ok=planar(m.arrays(),float(mu),steps,mode)
    last=n//STRIDE+1 if ok else (n-1)//STRIDE+1
    x=x[:last];r=r[:last]
    cm=(np.einsum('n,tni->ti',m.mass,x)+np.einsum('d,tdi->ti',m.mb,r[:,:,:2]))/m.total
    return dict(x=x,R=r,pressure=p[:last],stats=stats[:last],cm=cm,steps=n,ok=ok)
