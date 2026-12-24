"""Exact reverse sweep of the discrete update in mechanics.py, with frame checkpoints."""
import math
from common import EXPLICIT
import numpy as np
from numba import njit
from mechanics import (basis,kinematics,elastic,bonds,omega,tie,friction,cayley,loads,
                       DT,TAU,EPS,V0,ALPHA,RATIO,KW,arrays,roll,initial,G0)

@njit(cache=True)
def elastic_vjp(x,v,A,field,bf,bn,bx,bv,dpr,dw):
    cells,grad,r,hg,N,w,pr,mass,K,local,mb,I,MU=A
    F=np.empty((3,3));D=np.empty_like(F);B=np.empty_like(F);U=np.empty_like(F)
    ax=np.empty_like(F);av=np.empty_like(F);V=np.empty_like(F)
    P=np.empty_like(F);tmp=np.empty_like(F);buf=np.empty_like(F)
    xc=np.empty(3);vc=np.empty(3);bc=np.empty(3);dummy=np.empty(3)
    for e in range(len(cells)):
        idx=cells[e]
        basis(x,v,idx,grad,F,D,xc,vc)
        J=kinematics(F,D,B,U)
        # P here denotes the adjoint to the integrated first Piola stress.
        basis(bf,bf,idx,grad,P,buf,bc,dummy)
        g,eta=pr[e,0],pr[e,1]
        a=RATIO*math.log(J)-1.
        s=0.;dg=0.;dh=0.;dm=0.
        for i in range(3):
            for j in range(3):
                B[i,j]/=J
                P[i,j]*=-1.
                s+=P[i,j]*B[i,j]
                dg+=P[i,j]*(F[i,j]+a*B[i,j])
            dm-=P[i,0]*field[i]
            dpr[e,3]-=P[i,1]*field[i]
        # U=F.T D+D.T F. V=F.T P+P.T F. tmp=B P.T.
        for i in range(3):
            for j in range(3):
                z=0.;y=0.
                for k in range(3):
                    z+=F[k,i]*P[k,j]+P[k,i]*F[k,j]
                    y+=B[i,k]*P[j,k]
                    dh+=P[i,j]*F[i,k]*U[k,j]
                V[i,j]=z
                tmp[i,j]=y
        for i in range(3):
            for j in range(3):
                z=g*(P[i,j]+RATIO*s*B[i,j])
                y=0.
                for k in range(3):
                    z+=eta*(P[i,k]*U[k,j]+D[i,k]*V[k,j])-g*a*tmp[i,k]*B[k,j]
                    y+=eta*F[i,k]*V[k,j]
                ax[i,j]=z
                av[i,j]=y
        miny=1e10
        for l in range(8):
            j=idx[l]
            miny=min(miny,x[j,1])
            for i in range(3):
                # Hourglass residual is a symmetric orthogonal projector.
                z=bf[j,i]-bc[i]
                du=0.;dv=0.
                for k in range(3):
                    z+=P[i,k]*r[l,k]
                    du+=ax[i,k]*grad[l,k]
                    dv+=av[i,k]*grad[l,k]
                bx[j,i]+=du-g*hg*z
                bv[j,i]+=dv-eta*hg*z
                dg-=hg*z*(x[j,i]-xc[i])
                dh-=hg*z*(v[j,i]-vc[i])
        dpr[e,0]+=dg;dpr[e,1]+=dh;dpr[e,2]+=dm
        if miny<EPS:
            for p in range(len(N)):
                y=0.
                for l in range(8):
                    y+=N[p,l]*x[idx[l],1]
                if y<EPS:
                    s=0.
                    for l in range(8):
                        s+=N[p,l]*bn[idx[l]]
                    dw[e,p]+=s*KW*(EPS-y)**2
                    z=-2*KW*w[e,p]*(EPS-y)*s
                    for l in range(8):
                        bx[idx[l],1]+=z*N[p,l]

@njit(cache=True)
def omega_vjp(Q,L,I,a):
    r=(Q.T@L)/I
    q=(Q.T@a)/I
    return np.outer(a,r)+np.outer(L,q),Q@q

@njit(cache=True)
def rigid_vjp(x,v,R,R1,bR,bR1,field,K,local,mb,I,bf,bx,bv,dk,dl,battery):
    c,u,L,Q=R[0],R[1],R[2],R[3:]
    bR.fill(0.)
    bR[0]=bR1[0]
    bR[1]=bR1[1]+DT*bR1[0]
    bforce=bR[1]*(DT/mb)
    w1=omega(Q,R1[2],I)
    # (I-H) Q1=(I+H) Q. Differentiate this implicit identity.
    Z=cayley(w1).T.copy()
    T=.5*(np.eye(3)+Z)@bR1[3:]
    t=T@(Q+R1[3:]).T
    a=(.5*DT)*np.array([t[2,1]-t[1,2],t[0,2]-t[2,0],t[1,0]-t[0,1]])
    dQ,bL=omega_vjp(Q,R1[2],I,a)
    bR[3:]=Z@bR1[3:]+dQ
    bR[2]=bR1[2]+bL
    bt=DT*bR[2]
    n=Q[:,1].copy()
    if battery:bR[3:,1]-=ALPHA*((bt@np.cross(n,field))*field+(n@field)*np.cross(field,bt))
    wo=omega(Q,L,I)
    bw=np.zeros(3);d=np.empty(3);a=np.empty(3);bd=np.empty(3)
    for i in range(len(x)):
        tie(Q,local[i],wo,c,u,x[i],v[i],K[i],a,d)
        for j in range(3):
            h,s=(j+1)%3,(j+2)%3
            t1=bforce[j]-bf[i,j]+bt[h]*a[s]-bt[s]*a[h]
            dk[i]+=t1*d[j]
            bd[j]=K[i]*t1
            bx[i,j]+=bd[j]
            bv[i,j]+=TAU*bd[j]
            bR[0,j]-=bd[j]
            bR[1,j]-=TAU*bd[j]
        for j in range(3):
            h,s=(j+1)%3,(j+2)%3
            bw[j]-=TAU*(a[h]*bd[s]-a[s]*bd[h])
            ba=K[i]*(d[h]*bt[s]-d[s]*bt[h])-bd[j]-TAU*(bd[h]*wo[s]-bd[s]*wo[h])
            for p in range(3):
                bR[3+j,p]+=ba*local[i,p]
                dl[i,p]+=ba*Q[j,p]
    dQ,bL=omega_vjp(Q,L,I,bw)
    bR[3:]+=dQ
    bR[2]+=bL

@njit(cache=True,nogil=True)
def reverse_chunk(X,V,R,A,start,ax,av,aR,params,coef,n_over_m):
    dm,dk,dl,dpr,dw=params
    cells,grad,r,hg,N,w,pr,mass,K,local,mb,I,MU=A
    f=np.empty_like(ax);n=np.empty(len(ax))
    bx=np.empty_like(ax);bv=np.empty_like(av);bR=np.empty_like(aR)
    for t in range(len(X)-2,-1,-1):
        field,gravity=loads(start+t)
        x,v=X[t],V[t]
        f.fill(0.);n.fill(0.)
        elastic(x,v,cells,grad,r,hg,N,w,pr,field,f,n)
        for d in range(2):bonds(x,v,R[t,d],K[d],local[d],I[d],field,f,d==0)
        for i in range(len(mass)):
            s=DT/mass[i]
            vx=v[i,0]+s*f[i,0];vy=v[i,1]+s*f[i,1]-DT*gravity;vz=v[i,2]+s*f[i,2]
            j,k=friction(vx,vy,vz,s*n[i],MU)
            a=av[i,0]+DT*ax[i,0];b=av[i,1]+DT*ax[i,1];c=av[i,2]+DT*ax[i,2]
            m=MU*j
            z=vx*vx+vz*vz+V0*V0
            z3=(z+m*m)**1.5
            r1=(vx*a+vz*c)/z3
            bj=b-MU*z*r1
            # Normal support at the first substep of the saved frame.
            if t==0 and coef!=0.:
                bj+=coef*mass[i]/DT
                dm[i]+=coef*(j/DT-n_over_m)
            q=vy if EXPLICIT else vy+j
            vy2=.03**2+q*q
            stiffness=(s*n[i])*(.65*.03**2)/(vy2**1.5)
            slope=1. if EXPLICIT else 1./(1.+stiffness)
            bn=bj*(1-.65*q/math.sqrt(vy2))*slope
            bv[i,0]=a*k+r1*m*vx
            bv[i,1]=b-bj*stiffness*slope
            bv[i,2]=c*k+r1*m*vz
            dm[i]-=s/mass[i]*bn*n[i]
            n[i]=s*bn
            for h in range(3):
                bx[i,h]=ax[i,h]
                dm[i]-=s/mass[i]*bv[i,h]*f[i,h]
                f[i,h]=s*bv[i,h]
        for d in range(2):rigid_vjp(x,v,R[t,d],R[t+1,d],bR[d],aR[d],field,K[d],local[d],mb[d],I[d],f,bx,bv,dk[d],dl[d],d==0)
        elastic_vjp(x,v,A,field,f,n,bx,bv,dpr,dw)
        ax[:]=bx;av[:]=bv;aR[:]=bR

def backward(grid,d,name,ratio,pulse=None,resume=None):
    """Independent scalar reverse. Recompute one frame at a time."""
    x,v,R=d['x'],d['v'],d['R']
    ax=np.zeros_like(x[0]);av=np.zeros_like(ax);aR=np.zeros_like(R[0])
    params=tuple(np.zeros_like(s) for s in (grid.mass,grid.bond,grid.local,grid.prop,grid.W))
    A=arrays(grid)
    stride=int(d['stride'])
    X,V,Z=initial(grid,stride)
    error=0.
    last=len(x)-1
    if resume is not None:
        last=int(resume['j']);error=float(resume['error'])
        for i,b in enumerate([ax,av,aR,*params]):b[:]=resume['a%d'%i]
    z=d['cm'][160:,2]-d['cm'][160,2]
    for j in range(last,0,-1):
        coef=nm=0.
        if name in ('D','lateral') and j>=160:
            k=0 if name=='D' else 2
            a=({320:.25,160:-.25}.get(j,0.) if k==0 else 2.*(z[j-160] if j!=160 else -z.sum())/161)
            s=a/grid.total
            ax[:,k]+=s*grid.mass
            aR[:,0,k]+=s*grid.mb
            params[0][:]+=s*(x[j,:,k]-d['cm'][j,k])
        if name=='tilt' and j>=160:
            u,b=R[j,:,4,1],R[j,:,5,1]
            q=np.arctan2(b,u)/(161*(u*u+b*b))
            aR[:,5,1]+=q*u
            aR[:,4,1]-=q*b
        if name=='weak' and j>160:
            nm=ratio[j-1]*G0
            coef=-2*max(0.,.1-ratio[j-1])/(160*grid.total*G0)
        X[0]=x[j-1];V[0]=v[j-1];Z[0]=R[j-1]
        start=(j-1)*stride
        roll(X,V,Z,A,start,np.ones(9),stride,False)
        error=max(error,abs(X[-1]-x[j]).max(),abs(Z[-1]-R[j]).max(),abs(V[-1]-v[j]).max())
        reverse_chunk(X,V,Z,A,start,ax,av,aR,params,coef,nm)
        if pulse is not None and (j-1)%40==0:pulse(j-1,error,[ax,av,aR,*params])
    assert error<1e-10
    return grid.pullback((*params,aR)),dict(checkpoint_error=error,replay_steps=stride*(len(x)-1),
            initial_state_norm=np.linalg.norm(ax),force_reassemblies=stride*(len(x)-1))
