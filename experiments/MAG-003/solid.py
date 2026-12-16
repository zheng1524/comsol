"""Total Lagrangian plane-strain FEM. SI internally. Two overlaid P1 triangulations."""
from pathlib import Path
import json
import time
import numpy as np
from numba import njit

ROOT = Path(__file__).resolve().parent
C = json.loads((ROOT / "config.json").read_text())
VIEWS = tuple(C["friction"])


def grid(tags, div, heavy=1., stiff=1.):
    """Share nodes across interfaces. Two half-weight meshes cancel diagonal preference."""
    j, i = np.nonzero(np.repeat(np.repeat(tags,div,0),div,1))
    mat = tags[j//div,i//div]
    n = tags.shape[1]*div+1
    cells = (i+j*n)[:,None]+np.array([0,1,n+1,n])
    ids, cells = np.unique(cells,return_inverse=True)
    cells = cells.reshape(-1,4)
    h = C["cell_m"]/div
    x = np.column_stack((ids%n,ids//n))*h
    x[:,1] -= x[:,1].min()
    # Each right triangle has a corner node and an x and y neighbor.
    ix = np.array([[0,1,3],[1,0,2],[2,3,1],[3,2,0]])
    tri = cells[:,ix].reshape(-1,3).astype(np.int32)
    vol = h*h*C["depth_m"]
    rho = np.array(C["rho"],float)[mat]
    rho[mat>=3] *= heavy
    mass = np.bincount(cells.ravel(),np.repeat(rho*vol/4,4))
    E = np.array(C["young_Pa"],float)[mat]
    E[mat>=3] *= stiff
    G = E/(2*(1+C["poisson"]))
    M = C["remanent_M_A_m"]*(mat==2)*np.where(i<C["nx"]*div//2,1.,-1.)
    prop = np.column_stack((G,M,mat))
    return x, cells, tri, mass, prop, h


@njit(cache=True,inline="always")
def magnetic(a,b,c,d,m,bx,by,rotate):
    """dW/dF for remanence (m,0). Polar factor uses det F > 0."""
    if not rotate:
        return -m*bx,0.,-m*by,0.
    u,v = a+d,c-b
    r2 = u*u+v*v
    q = m*(by*u-bx*v)/(r2*np.sqrt(r2))
    return q*v,q*u,-q*u,q*v


@njit(cache=True,inline="always")
def project(gap, vx, vy, dt, friction):
    # Inelastic impact on the first step crossing the floor, then persistent contact.
    if gap+dt*vy > 0 or vy>=0:
        return vx,vy,0.
    t = min(abs(vx),-friction*vy)
    return (vx-t if vx>=0 else vx+t),0.,-vy


@njit(cache=True,nogil=True)
def integrate(x, tri, mass, prop, h, thick, nu, eta, g, fr, dt, nb, nf, start, score, amp, rotate):
    v = np.zeros_like(x)
    f = np.zeros_like(x)
    pos = np.zeros((nf+1,len(x),2))
    pos[0] = x
    impulse = np.zeros_like(pos)
    field = np.zeros((nf+1,2))
    # Outputs are extrema across every integration step, not just snapshots.
    lo,hi,mod,maxsv = 1.,1.,0.,1.
    airborne = longest = 0
    volume = h*h*thick/4
    invh = 1/h
    ratio = 2*nu/(1-2*nu)
    for k in range(nf*nb):
        fi = 1+k//nb
        phase = (k-start*nb)/(24.*nb)
        s = amp*min(1.,max(0.,phase))
        bx,by = .5*s*np.cos(2*np.pi*phase),s*np.sin(2*np.pi*phase)
        f.fill(0.)
        for e in range(len(tri)):
            i,j,l = tri[e,0],tri[e,1],tri[e,2]
            sx = invh if (e%4==0 or e%4==3) else -invh
            sy = invh if e%4<2 else -invh
            a,b = (x[j,0]-x[i,0])*sx,(x[l,0]-x[i,0])*sy
            c,d = (x[j,1]-x[i,1])*sx,(x[l,1]-x[i,1])*sy
            J = a*d-b*c
            if not .22<J<3.:
                return k,pos,impulse,field,lo,hi,mod,maxsv,longest
            lo,hi = min(lo,J),max(hi,J)
            tr = a*a+b*b+c*c+d*d
            sv = np.sqrt(.5*(tr+np.sqrt(max(0.,tr*tr-4*J*J))))
            maxsv = max(maxsv,sv)
            if prop[e//4,2]>=3:
                mod = max(mod,sv-1,1-J/sv)
            # P = G F + (lambda log J - G) F^-T + J eta (L + L^T) F^-T + Pmag
            G,m = prop[e//4,0],prop[e//4,1]
            bulk = G*(ratio*np.log(J)-1)/J
            u,w = (v[j,0]-v[i,0])*sx,(v[l,0]-v[i,0])*sy
            r,t = (v[j,1]-v[i,1])*sx,(v[l,1]-v[i,1])*sy
            xx = bulk+2*eta*(u*d-w*c)/J
            yy = bulk+2*eta*(t*a-r*b)/J
            xy = eta*(w*a-u*b+r*d-t*c)/J
            p,q,z,o = magnetic(a,b,c,d,m,bx,by,rotate)
            fx = (G*a+xx*d-xy*b+p)*volume*sx
            fy = (G*c+xy*d-yy*b+z)*volume*sx
            gx = (G*b+xy*a-xx*c+q)*volume*sy
            gy = (G*d+yy*a-xy*c+o)*volume*sy
            f[j,0] -= fx
            f[j,1] -= fy
            f[l,0] -= gx
            f[l,1] -= gy
            f[i,0] += fx+gx
            f[i,1] += fy+gy
        grounded = False
        for i in range(len(x)):
            vx = v[i,0]+dt*f[i,0]/mass[i]
            vy = v[i,1]+dt*(f[i,1]/mass[i]-g)
            tx,ty,dv = project(x[i,1],vx,vy,dt,fr)
            v[i,0],v[i,1] = tx,ty
            x[i,0] += dt*tx
            if dv>0:
                x[i,1] = 0.
                impulse[fi,i,0] += mass[i]*(tx-vx)
                impulse[fi,i,1] += mass[i]*dv
                grounded = True
            else:
                x[i,1] += dt*ty
        if fi>score:
            airborne = 0 if grounded else airborne+1
            longest = max(longest,airborne)
        if (k+1)%nb==0:
            pos[fi] = x
            field[fi,0],field[fi,1] = bx,by
    return nf*nb,pos,impulse,field,lo,hi,mod,maxsv,longest


def simulate(tags, env="ref", div=1, scale=1., cycles=None, warm=None, amp=1.,
             mu=None, heavy=1., stiff=1., rotate=False, save=None, viscosity=None):
    begin = time.perf_counter()
    cycles = C["score_periods"] if cycles is None else cycles
    warm = C["warm_periods"] if warm is None else warm
    mu = C["friction"][env] if mu is None else mu
    eta = C["viscosity_Pa_s"] if viscosity is None else viscosity
    T, fpc = C["period_s"], C["frames_per_cycle"]
    assert fpc==24
    start = C["settle_periods"]*fpc
    t0 = start+warm*fpc
    nf = t0+cycles*fpc
    nb = int(np.ceil(T*div/(fpc*C["dt_s"]*scale)))
    dt = T/(nb*fpc)
    x,cells,tri,mass,prop,h = grid(tags,div,heavy,stiff)
    k,xy,impulse,B,lo,hi,mod,sv,gap = integrate(x,tri,mass,prop,h,C["depth_m"],C["poisson"],eta,
                      C["g_m_s2"],mu,dt,nb,nf,start,t0,amp*C["B_T"],rotate)
    out = dict(env=env,mu=mu,div=div,dt_s=dt,steps=k,cycles=cycles,warm=warm,amp_T=amp*C["B_T"],
               heavy=heavy,stiff=stiff,eta=eta,law="R" if rotate else "F",mass_mg=mass.sum()*1e6,
               min_J=lo,max_J=hi,module_strain=mod,stretch=sv,max_air_ms=gap*dt*1000,
               nodes=len(mass),status="jacobian")
    if k==nf*nb:
        xy *= 1e3
        com = np.einsum("fni,n->fi",xy,mass)/mass.sum()
        steps = np.diff(com[t0::fpc,0])
        rates = float(steps.mean())
        y = xy[t0:,:,1]
        X = xy[0,:,0]
        left,right = X<=np.quantile(X,.20),X>=np.quantile(X,.80)
        center = abs(X-12)<=2.
        arch = y[:,center].mean(1)-.5*(y[:,left].mean(1)+y[:,right].mean(1))
        span = xy[t0:,right,0].mean(1)-xy[t0:,left,0].mean(1)
        N = impulse[t0+1:,:,1]
        total = N.sum(1)
        front = (N*(xy[t0+1:,:,0]>com[t0+1:,0,None])).sum(1)/np.maximum(total,1e-30)
        frac = front.reshape(cycles,fpc)
        switches = (frac.min(1)<.4)&(frac.max(1)>.6)
        spans = np.ptp(arch[1:].reshape(cycles,fpc),axis=1)
        relative = xy[t0:]-com[t0:,None,:]
        dist2 = np.sum((relative[fpc:]-relative[:-fpc])**2,axis=-1)
        residual = np.sqrt(dist2@(mass/mass.sum())).max() if len(dist2) else 0.
        state = "ok"
        if mod>.10 or sv>1.8 or span.min()<5 or gap*dt>.0025:
            state = "integrity"
        elif np.ptp(steps)>max(.08,.35*abs(rates)) or residual>.45:
            state = "unsettled"
        out.update(step_mm=steps.tolist(),mean_mm=rates,total_mm=steps.sum(),status=state,
                   span_min_mm=span.min(),arch_mm=np.ptp(arch),front_swing=np.ptp(front),
                   arch_exchange=bool(switches.all() and spans.min()>=.05),
                   switches=int(switches.sum()),repeat_mm=residual,
                   weight_ratio=N.sum()/(cycles*T*mass.sum()*C["g_m_s2"]),
                   com_range_mm=np.ptp(com[:,0]),backslip_mm=-np.minimum(np.diff(com[t0:,0]),0.).sum()/cycles)
        if save:
            np.savez_compressed(save,xy_mm=xy.astype("f4"),cells=cells,kind=prop[:,2].astype("u1"),
               magnetic=prop[:,1],com_mm=com,mass_kg=mass,field_T=B,impulse_Ns=impulse,
               t0=t0,time_s=np.arange(nf+1)*T/fpc,front=front,arch_mm=arch,span_mm=span,labels=tags)
    out["wall_s"] = time.perf_counter()-begin
    return out
