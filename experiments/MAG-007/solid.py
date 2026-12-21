"""MAG-003 style explicit Lagrangian solver. mm, mg, s. No external solver."""
import math
import numpy as np
from numba import njit

@njit(cache=True)
def separation(x,ring):
    """Lower bound for distance between disjoint exterior segments, capped at 0.20 mm."""
    d2 = .2**2
    n = len(ring)
    for i in range(n):
        a,b = ring[i-1],ring[i]
        u,v = x[b,0]-x[a,0],x[b,1]-x[a,1]
        for j in range(i+2,n):
            if i==0 and j==n-1:
                continue
            c,d = ring[j-1],ring[j]
            if (min(x[a,0],x[b,0])>max(x[c,0],x[d,0])+.2 or
                min(x[c,0],x[d,0])>max(x[a,0],x[b,0])+.2 or
                min(x[a,1],x[b,1])>max(x[c,1],x[d,1])+.2 or
                min(x[c,1],x[d,1])>max(x[a,1],x[b,1])+.2):
                continue
            p,q = x[d,0]-x[c,0],x[d,1]-x[c,1]
            r,s = x[c,0]-x[a,0],x[c,1]-x[a,1]
            det = u*q-v*p
            if abs(det)>1e-18 and 0<=(r*q-s*p)/det<=1 and 0<=(r*v-s*u)/det<=1:
                return 0.
            for k in range(4):
                l,m,z = (a,b,c) if k==0 else (a,b,d) if k==1 else (c,d,a) if k==2 else (c,d,b)
                dx,dy = x[m,0]-x[l,0],x[m,1]-x[l,1]
                rx,ry = x[z,0]-x[l,0],x[z,1]-x[l,1]
                t = min(1.,max(0.,(rx*dx+ry*dy)/(dx*dx+dy*dy+1.e-30)))
                d2 = min(d2,(rx-t*dx)**2+(ry-t*dy)**2)
    return math.sqrt(d2)

@njit(cache=True, inline="always")
def slip(trial, old, eff_inv, limit, vreg):
    # Solve jt=-limit*clip(v_after/vreg,-1,1) on this contact.
    j = (eff_inv*old-trial)*limit/(vreg+eff_inv*limit)
    return min(limit,max(-limit,j))

@njit(cache=True, nogil=True)
def integrate(v0,q,tri,grad,pr,bulk,m,free,rigid,ring,grounded,R,M,I,
              mu,dt,sub,nf,fpc,T,bx0,by0,vreg,gravity,alpha,mrx,mry):
    n = len(m)
    x = v0.copy()
    v = np.zeros_like(x)
    f = np.zeros_like(x)
    hist = np.zeros((nf+1,n,2))
    hist[0] = x
    jn = np.zeros((nf+1,n))
    jt = np.zeros_like(jn)
    motion = np.zeros((nf+1,6))
    invm = 1./m[free]
    dis = v0-R
    X,Y = R
    U,V,W,theta = 0.,0.,0.,0.
    lo,hi,stretch,pen,turn = 1.,1.,1.,0.,0.
    rescan,travel,clear = 0.,0.,1.
    normal = np.zeros(4)
    tangent = np.zeros(4)
    pressure = np.empty(len(q))
    pkx,pky = 0.,0.
    back,forward,air,maxair = 0.,0.,0.,0.
    tot = m[free].sum()+M
    errx,erry,wind = 0.,0.,1.e6
    for it in range(sub*nf):
        fi = 1+it//sub
        phase = it/(sub*fpc)
        s = min(1.,max(0.,phase-2.))
        ramp = s*s*(3-2*s)
        bx = bx0*ramp*math.cos(2*math.pi*phase)
        by = by0*ramp*math.sin(2*math.pi*phase)
        gravity_now = gravity*min(1.,2*phase)
        f.fill(0.)
        for k in range(len(q)):
            i,j,l,h = q[k,0],q[k,1],q[k,2],q[k,3]
            diag = (x[l,0]-x[i,0])*(x[h,1]-x[j,1])-(x[l,1]-x[i,1])*(x[h,0]-x[j,0])
            pressure[k] = (diag*bulk[k,0]-1.)*bulk[k,1]
        for k in range(len(tri)):
            i,j,l = tri[k,0],tri[k,1],tri[k,2]
            g1,g2 = grad[k,0,0],grad[k,1,0]
            h1,h2 = grad[k,0,1],grad[k,1,1]
            x1,x2 = x[j,0]-x[i,0],x[l,0]-x[i,0]
            y1,y2 = x[j,1]-x[i,1],x[l,1]-x[i,1]
            a,b = x1*g1+x2*g2,x1*h1+x2*h2
            c,d = y1*g1+y2*g2,y1*h1+y2*h2
            J = a*d-b*c
            if not .2<J<3.:
                return -1,it,hist,jn,jt,motion,lo,hi,stretch,pen,turn,maxair,clear,wind,errx,erry
            lo,hi = min(lo,J),max(hi,J)
            tr = a*a+b*b+c*c+d*d
            sv = .5*(tr+math.sqrt(max(0.,tr*tr-4*J*J)))
            stretch = max(stretch,sv)
            # 3D isochoric invariant with F33=1. Mean-area pressure per parent Q4.
            G = pr[k,0]*J**(-2./3.)
            p = pressure[k//4]*pr[k,3]+pr[k,4]*(J-1)-G*(tr+1)/(3*J)
            x1,x2 = v[j,0]-v[i,0],v[l,0]-v[i,0]
            y1,y2 = v[j,1]-v[i,1],v[l,1]-v[i,1]
            u,w = x1*g1+x2*g2,x1*h1+x2*h2
            r,t = y1*g1+y2*g2,y1*h1+y2*h2
            eta = pr[k,1]/J
            xx = p+2*eta*(u*d-w*c)
            yy = p+2*eta*(t*a-r*b)
            xy = eta*(w*a-u*b+r*d-t*c)
            # -B outer M0, bonded core. Each stress already includes reference volume.
            A,B = G*a+xx*d-xy*b-pr[k,2]*bx,G*b+xy*a-xx*c
            D,E = G*c+xy*d-yy*b-pr[k,2]*by,G*d+yy*a-xy*c
            fx,fy = A*g1+B*h1,D*g1+E*h1
            gx,gy = A*g2+B*h2,D*g2+E*h2
            f[i,0]+=fx+gx
            f[i,1]+=fy+gy
            f[j,0]-=fx
            f[j,1]-=fy
            f[l,0]-=gx
            f[l,1]-=gy
        for k in range(len(free)):
            i = free[k]
            v[i,0] += dt*f[i,0]*invm[k]
            v[i,1] += dt*(f[i,1]*invm[k]-gravity_now)
        V -= dt*gravity_now
        # Axisymmetric cell lies flat in case coordinates. Energy
        # -alpha/2 * B_parallel^2 - m_r . B_local (alpha in A m^2/T).
        bp = bx*math.cos(theta)+by*math.sin(theta)
        bn = by*math.cos(theta)-bx*math.sin(theta)
        W += dt*1.e12*((alpha*bp+mrx)*bn-mry*bp)/I
        for i in rigid:
            U += dt*f[i,0]/M
            V += dt*f[i,1]/M
            W += dt*((x[i,0]-X)*f[i,1]-(x[i,1]-Y)*f[i,0])/I
        N,F = 0.,0.
        for i in grounded:
            dv = -x[i,1]/dt-v[i,1]
            if dv>0:
                j = m[i]*dv
                t = slip(v[i,0],0.,1./m[i],mu*j,vreg)
                v[i,0]+=t/m[i]
                v[i,1]+=dv
                jn[fi,i]+=j
                jt[fi,i]+=t
                N+=j
                F+=t
        # All four rigid corners can contact, with common rotational inertia.
        # Straight segment clearance is affine along the edge.
        normal.fill(0.)
        tangent.fill(0.)
        for sweep in range(16):
            change = 0.
            for k in range(4):
                i = n-4+k
                rx,ry = x[i,0]-X,x[i,1]-Y
                old = normal[k]
                dv = -x[i,1]/dt-V-W*rx
                if dv<=0 and old==0:
                    continue
                normal[k] = max(0.,old+dv/(1/M+rx*rx/I))
                dn = normal[k]-old
                V += dn/M
                W += dn*rx/I
                old = tangent[k]
                tangent[k] = slip(U-W*ry,old,1/M+ry*ry/I,mu*normal[k],vreg)
                dj = tangent[k]-old
                U += dj/M
                W -= dj*ry/I
                change = max(change,abs(dn),abs(dj))
            if change<1.e-9:
                break
        for k in range(4):
            jn[fi,n-4+k]+=normal[k]
            jt[fi,n-4+k]+=tangent[k]
            N+=normal[k]
            F+=tangent[k]
        pkx+=F
        pky+=N-dt*gravity_now*tot
        X+=U*dt
        Y+=V*dt
        theta+=W*dt
        turn = max(turn,abs(theta))
        if turn>math.pi*.5:
            return -2,it,hist,jn,jt,motion,lo,hi,stretch,pen,turn,maxair,clear,wind,errx,erry
        co,si = math.cos(theta),math.sin(theta)
        for i in rigid:
            dx = dis[i,0]*co-dis[i,1]*si
            dy = dis[i,1]*co+dis[i,0]*si
            x[i,0],x[i,1] = X+dx,Y+dy
            v[i,0],v[i,1] = U-dy*W,V+dx*W
        vmax2 = 0.
        for i in free:
            x[i,0]+=v[i,0]*dt
            x[i,1]+=v[i,1]*dt
        for i in ring:
            vmax2 = max(vmax2,v[i,0]**2+v[i,1]**2)
            pen = max(pen,-x[i,1])
        wind = min(wind,.5*(x[n-4,1]+x[n-3,1]))
        travel += dt*math.sqrt(vmax2)
        if travel>=rescan:
            sep = separation(x,ring)
            clear = min(clear,sep)
            if sep<1.e-5:
                return -3,it,hist,jn,jt,motion,lo,hi,stretch,pen,turn,maxair,clear,wind,errx,erry
            travel,rescan = 0.,sep*.38
        if phase>=4.:
            air = 0. if N>0 else air+dt
            maxair = max(air,maxair)
            back += max(0.,-pkx)*dt/tot
            forward += max(0.,pkx)*dt/tot
        if (it+1)%sub==0:
            hist[fi] = x
            motion[fi,0],motion[fi,1] = pkx/tot,pky/tot
            motion[fi,2],motion[fi,3] = theta,W
            motion[fi,4],motion[fi,5] = back,forward
            px,py = M*U,M*V
            for i in free:
                px+=m[i]*v[i,0]
                py+=m[i]*v[i,1]
            errx = max(errx,abs(px-pkx)/tot)
            erry = max(erry,abs(py-pky)/tot)
    return 0,sub*nf,hist,jn,jt,motion,lo,hi,stretch,pen,turn,maxair,clear,wind,errx,erry
