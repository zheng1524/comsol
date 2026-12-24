"""3D total Lagrangian material points, trilinear background grid, mg/mm/ms.
A step advances velocities then positions. VJPs live in adjoint.py.
"""
import numpy as np
import math
from numba import njit
from common import CFG,S,EXPLICIT
B0=math.sqrt(S['B_rms_squared_mT2'])*.001

DT=S['dt_ms']
T=S['T_ms']
G0=.00981
PER=round(T/DT)
STRIDE=PER//S['frames_per_cycle']
STEPS=S['cycles']*PER
assert PER*DT==T and PER%STRIDE==0
RATIO=2*CFG['nu']/(1-2*CFG['nu'])
KW=S['wall_k']
EPS=S['wall_radius_mm']
V0=S['regularization_mm_ms']

TAU=S['bond_tau_ms']
BC=CFG['battery']
ALPHA=BC['delta_chi']*math.pi*(BC['diameter_mm']/2)**2*BC['height_mm']*.001/(4e-7*math.pi)
# Relative coordinates measured from the mesh origin. Smooth field activation.
@njit(cache=True)
def loads(k):
    t=k/PER
    s=min(1.,max(0.,t-2))
    a=s*s*(3-2*s)
    return np.array([B0*a*math.cos(2*math.pi*t),B0*a*math.sin(2*math.pi*t),0.]),G0*min(1.,t*2)

@njit(cache=True,inline="always")
def basis(x,v,c,grad,F,D,xc,vc):
    for j in range(3):
        sx=0.; sv=0.
        for a in range(3):
            F[j,a]=0.
            D[j,a]=0.
        for l in range(8):
            i=c[l]
            p=x[i,j];u=v[i,j]
            sx+=p;sv+=u
            for a in range(3):
                F[j,a]+=p*grad[l,a]
                D[j,a]+=u*grad[l,a]
        xc[j]=.125*sx
        vc[j]=.125*sv

@njit(cache=True,inline="always")
def kinematics(F,D,B,U):
    # cof F and time derivative of C = F.T F.
    for i in range(3):
        j,k=(i+1)%3,(i+2)%3
        for m in range(3):
            p,q=(m+1)%3,(m+2)%3
            B[i,m]=F[j,p]*F[k,q]-F[j,q]*F[k,p]
            U[i,m]=0.
            for h in range(3):
                U[i,m]+=F[h,i]*D[h,m]+F[h,m]*D[h,i]
    return F[0,0]*B[0,0]+F[0,1]*B[0,1]+F[0,2]*B[0,2]

@njit(cache=True)
def elastic(x,v,cells,grad,r,hg,N,w,pr,field,f,n):
    F=np.empty((3,3));D=np.empty_like(F);P=np.empty_like(F)
    B=np.empty_like(F);U=np.empty_like(F)
    xc=np.empty(3);vc=np.empty(3)
    lo,hi,depth=1.,1.,0.
    for e in range(len(cells)):
        idx=cells[e]
        basis(x,v,idx,grad,F,D,xc,vc)
        J=kinematics(F,D,B,U)
        if not .15<J<4.:return -1.,J,depth
        lo=min(J,lo);hi=max(J,hi)
        G,eta,mag=pr[e,0],pr[e,1],pr[e,2]
        a=G*(RATIO*math.log(J)-1)/J
        for i in range(3):
            for j in range(3):
                P[i,j]=G*F[i,j]+a*B[i,j]
                for k in range(3):
                    P[i,j]+=eta*F[i,k]*U[k,j]
            P[i,0]-=mag*field[i]
            P[i,1]-=pr[e,3]*field[i]
        miny=1e10
        for l in range(8):
            i=idx[l]
            miny=min(miny,x[i,1])
            for j in range(3):
                t=0.;dx=x[i,j]-xc[j];dv=v[i,j]-vc[j]
                for a1 in range(3):
                    t+=P[j,a1]*grad[l,a1]
                    dx-=F[j,a1]*r[l,a1]
                    dv-=D[j,a1]*r[l,a1]
                f[i,j]-=t+hg*(G*dx+eta*dv)
        # Trilinear interpolation is convex. Skip only when every sample
        # is guaranteed to be in the zero-force branch of the wall potential.
        if miny<EPS:
            for p in range(len(N)):
                y=0.
                for l in range(8):
                    y+=N[p,l]*x[idx[l],1]
                if y<EPS:
                    force=KW*w[e,p]*(EPS-y)**2
                    if w[e,p]>.5*abs(8*r[0,0]*r[0,1]*r[0,2])/len(N):depth=max(depth,-y)
                    for l in range(8):
                        n[idx[l]]+=N[p,l]*force
    return lo,hi,depth

@njit(cache=True,inline="always")
def hat(a):
    return np.array([[0.,-a[2],a[1]],[a[2],0.,-a[0]],[-a[1],a[0],0.]])

@njit(cache=True)
def cayley(w):
    H=hat(w)*(.5*DT)
    return np.eye(3)+(2./(1.+(.5*DT)**2*(w@w)))*(H+H@H)

@njit(cache=True)
def omega(Q,L,I):
    return Q@((Q.T@L)/I)

@njit(cache=True,inline="always")
def tie(Q,l,w,c,u,x,v,K,a,d):
    for j in range(3):
        a[j]=Q[j,0]*l[0]+Q[j,1]*l[1]+Q[j,2]*l[2]
    for j in range(3):
        k,h=(j+1)%3,(j+2)%3
        d[j]=x[j]-c[j]-a[j]+TAU*(v[j]-u[j]-w[k]*a[h]+w[h]*a[k])

@njit(cache=True)
def bonds(x,v,R,K,local,I,field,f,battery):
    c,u,L,Q=R[0],R[1],R[2],R[3:]
    w=omega(Q,L,I)
    n=Q[:,1].copy()
    tau=(-ALPHA if battery else 0.)*(n@field)*np.cross(n,field)
    force=np.zeros(3);a=np.empty(3);d=np.empty(3)
    slip=0.
    for i in range(len(x)):
        tie(Q,local[i],w,c,u,x[i],v[i],K[i],a,d)
        s=0.
        for j in range(3):
            h,r=(j+1)%3,(j+2)%3
            tau[j]+=K[i]*(a[h]*d[r]-a[r]*d[h])
            t=K[i]*d[j]
            f[i,j]-=t
            force[j]+=t
            s+=(x[i,j]-c[j]-a[j])**2
        if K[i]>8.:slip=max(slip,s)
    return force,tau,math.sqrt(slip)

@njit(cache=True)
def normal_impulse(vy,dn):
    if dn==0.:return 0.
    if EXPLICIT:return dn*(1-.65*vy/math.sqrt(.03**2+vy*vy))
    # q = v + dn*D(q), D' <= 0. Strictly increasing residual, unique bounded impulse.
    lo=.35*dn;hi=1.65*dn
    j=dn
    for it in range(62):
        q=vy+j
        s=math.sqrt(.03**2+q*q)
        f=j-dn*(1-.65*q/s)
        if abs(f)<2.e-15*(1+dn):break
        if f<0:lo=j
        else:hi=j
        h=j-f/(1+.65*dn*.03**2/(s*s*s))
        j=h if it<7 and lo<h<hi else .5*(lo+hi)
    return j

@njit(cache=True,inline="always")
def friction(vx,vy,vz,dn,MU):
    # Nonadhesive normal response, bounded approach damping and
    # regularized, dissipative Coulomb impulse. 30 mm/s damping scale.
    j=normal_impulse(vy,dn)
    t=j*MU
    z=math.sqrt(vx*vx+vz*vz+V0*V0+t*t)
    return j,1-t/z

@njit(cache=True)
def forward_step(x,v,R,x1,v1,R1,field,gravity,A,f,n,stats):
    cells,grad,r,hg,N,w,pr,mass,K,local,mb,I,MU=A
    n.fill(0.);f.fill(0.)
    lo,hi,depth=elastic(x,v,cells,grad,r,hg,N,w,pr,field,f,n)
    if lo<.15:return False
    for d in range(2):
        force,tau,slip=bonds(x,v,R[d],K[d],local[d],I[d],field,f,d==0)
        R1[d,1]=R[d,1]+DT/mb[d]*force
        R1[d,1,1]-=DT*gravity
        R1[d,0]=R[d,0]+DT*R1[d,1]
        R1[d,2]=R[d,2]+DT*tau
        R1[d,3:]=cayley(omega(R[d,3:],R1[d,2],I[d]))@R[d,3:]
        stats[3+d]=max(stats[3+d],slip)
    support=0.;work=0.
    for i in range(len(mass)):
        t=DT/mass[i]
        ax=v[i,0]+t*f[i,0];ay=v[i,1]+t*f[i,1]-DT*gravity;az=v[i,2]+t*f[i,2]
        j,k=friction(ax,ay,az,t*n[i],MU)
        v1[i,0]=ax*k;v1[i,1]=ay+j;v1[i,2]=az*k
        support+=mass[i]*j
        work+=mass[i]*(1-k)*(ax*ax+az*az)
        for a in range(3):
            x1[i,a]=x[i,a]+DT*v1[i,a]
    stats[0]=min(stats[0],lo);stats[1]=max(stats[1],hi)
    stats[2]=max(stats[2],depth)
    stats[5]+=support;stats[6]+=work
    stats[7]=0. if support>1.e-12 else stats[7]+DT
    stats[8]=max(stats[8],stats[7])
    return True

def arrays(grid):
    return (grid.cells,grid.grad,grid.lever,grid.hg,grid.N,grid.W,grid.prop,grid.mass,
            grid.bond,grid.local,grid.mb,grid.Is,grid.mu)

@njit(cache=True,nogil=True)
def roll(X,V,R,A,start,stats,frame=0,zero_load=False):
    f=np.empty_like(X[0]);n=np.empty(len(f))
    for t in range(len(X)-1):
        field,g=loads(start+t)
        if zero_load:field*=0.
        if zero_load==1:g=0.
        if not forward_step(X[t],V[t],R[t],X[t+1],V[t+1],R[t+1],field,g,A,f,n,stats):
            return t
    return len(X)-1

def initial(grid,steps):
    X=np.empty((steps+1,len(grid.nodes),3));V=np.empty_like(X);R=np.empty((steps+1,2,6,3))
    X[0]=grid.x0;V[0]=0;R[0]=grid.R0
    return X,V,R

def run_forward(grid,steps=STEPS,zero_load=False,prefix=None,pulse=None):
    A=arrays(grid)
    n=min(STRIDE,steps)
    assert steps%n==0
    X,V,R=initial(grid,n)
    frames=steps//n+1
    x=np.empty((frames,*X.shape[1:]));v=np.empty_like(x);r=np.empty((frames,2,6,3))
    x[0]=X[0];v[0]=V[0];r[0]=R[0]
    diagnostics=np.zeros((frames,9))
    diagnostics[:,:2]=1
    first=1
    if prefix is not None:
        assert prefix['stride']==n
        first=len(prefix['x'])
        assert first<=frames
        for u,k in [(x,'x'),(v,'v'),(r,'R'),(diagnostics,'stats')]:u[:first]=prefix[k]
        X[0]=x[first-1];V[0]=v[first-1];R[0]=r[first-1]
    for j in range(first,frames):
        if j>161:diagnostics[j,7]=diagnostics[j-1,7]
        done=roll(X,V,R,A,(j-1)*n,diagnostics[j],n,zero_load)
        if done!=n:
            return dict(failure=(j-1)*n+done+1,x=x[:j],v=v[:j],R=r[:j],stats=diagnostics[:j],stride=n)
        x[j]=X[0]=X[-1];v[j]=V[0]=V[-1];r[j]=R[0]=R[-1]
        if pulse is not None and j%40==0:pulse(j,x[:j+1],v[:j+1],r[:j+1],diagnostics[:j+1])
    cm=(np.einsum('tni,n->ti',x,grid.mass)+np.einsum('d,tdi->ti',grid.mb,r[:,:,0]))/grid.total
    return dict(x=x,v=v,R=r,cm=cm,stats=diagnostics,stride=n)
