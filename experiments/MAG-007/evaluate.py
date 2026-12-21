"""Compute scores and preserve lightweight motion evidence for every call."""
import time, math
import numpy as np
from geometry import C, OUT, save, read, decode, baseline, birth
from solid import integrate
from mesh import mesh, stability

T = C["T_s"]
FPC = C["frames_per_T"]
CELL = C["battery"]
ALPHA = (CELL["delta_chi"]*np.pi*(CELL["diameter_mm"]/2)**2*CELL["height_mm"]*1e-9/(4e-7*np.pi))
FIELDS = "v q tri grad pr bulk m free rigid ring grounded R M I".split()
def solve(a, mu, sub, nf=8*FPC, zero=False):
    b = np.array(C["B_mT"])*.001
    return integrate(*(a[k] for k in FIELDS),mu,T/(FPC*sub),sub,nf,FPC,T,
                     *b,C["regularization_mm_s"],0. if zero else C["gravity"]*1000,
                     ALPHA,*CELL["remanent_Am2_xy"])

def preflight():
    a = mesh(birth()[1])
    start = time.perf_counter()
    r = solve(a,.55,2000,1,True)
    print("compile", time.perf_counter()-start,r[:2])
    start = time.perf_counter()
    r = solve(a,.55,2000,4,True)
    err = abs(r[2]-a["v"]).max()
    print("zero load test",r[:2],err,"elapsed",time.perf_counter()-start,flush=True)
    assert r[0]==0 and err<1e-9
    # Free fall before applying the magnetic field. Verify the *prescribed*
    # gravity directly rather than reusing an acceleration inside the kernel.
    a["v"][:,1] += 3
    a["R"][1] += 3
    sub = 2000
    r = solve(a,.55,sub,4)
    dt = T/(sub*FPC)
    expected = -9810*dt**2*(4*sub)*(4*sub-1)/T
    assert r[0]==0 and abs(r[5][-1,1]-expected)<1e-8
    assert abs(r[2][-1,:,0]-a["v"][:,0]).max()<1e-9
    print("free fall",r[5][-1,1],expected,flush=True)
    return err

def features(g,a,x,jn):
    # Bending proxy: left tip relative to its attachment in the rotating case frame.
    ref = x[0]
    left = ref[:,0]<1e-8
    dx = x[:,left].mean(1)-x[:,-4]
    axis = (x[:,-3]-x[:,-4])/C["module_xyz_mm"][0]
    bend = dx[:,1]*axis[:,0]-dx[:,0]*axis[:,1]
    lt = ref[:,0]<g["bay"][0]-1e-8
    rt = ref[:,0]>g["bay"][0]+18+1e-8
    by_group = np.c_[jn[:,lt].sum(1),jn[:,~(lt|rt)].sum(1),jn[:,rt].sum(1)]
    return bend-bend[0],by_group

def evaluate(tag,env,z,mode="std"):
    output = OUT/"runs"/(tag+".json")
    zlist = None if z is None else list(z)
    if output.exists():
        r = read(output)
        assert r["env"]==env and r["mode"]==mode and np.allclose(r["z"] or [],zlist or [],atol=1e-12,rtol=0)
        return r
    t = time.perf_counter()
    g = baseline() if z is None else decode(z)
    div = C["mesh"]["refinement"]
    fine = mesh(g,div)
    limit = stability(fine)
    a = fine if mode=="fine" else mesh(g)
    sub = max(C["steps_per_frame"],math.ceil(T/(FPC*.69*limit)))
    if mode=="half":
        sub *= 2
    dt = T/(FPC*sub)
    mu = C["mu"][env]
    begin = time.perf_counter()
    code,k,x,jn,jt,motion,lo,hi,stretch,pen,turn,air,clear,wind,errx,erry = solve(a,mu,sub)
    sec = time.perf_counter()-begin
    status = []
    if code:
        status.append({-1:"jacobian",-2:"roll",-3:"self_intersection"}[code])
    if pen>C["penetration_limit_mm"]:
        status.append("penetration")
    if max(errx,erry)>1e-4 or not np.isfinite(x).all():
        status.append("solver")
    r = dict(tag=tag,env=env,mode=mode,mu=mu,z=zlist,dt_us=dt*1e6,stability_fine_us=limit*1e6,
             nsteps=k,nq=len(a["q"]),nodes=len(a["v"]),Jmin=lo,Jmax=hi,
             stretch=math.sqrt(stretch),rotation_deg=math.degrees(turn),clear_scan_mm=clear,
             pen_mm=pen,air_ms=air*1e3,window_min_mm=wind,impulse_error_mm_s=[errx,erry],
             solver_s=sec,S=None,passed=False,status=status)
    if not code:
        mass = a["view"]
        cm = np.einsum("tni,n->ti",x,mass)/mass.sum()
        i = 4*FPC
        steps = np.diff(cm[i::FPC,0])
        S = steps.mean()
        bend,support = features(g,a,x,jn)
        if np.max(np.abs(motion[i:,5]-motion[i:,4]-(cm[i:,0]-cm[i,0])))>1e-5:
            status.append("cm_balance")
        if np.any(x[:,a["v"][:,0]<1.e-8,0].mean(1)>x[:,-3,0]):
            status.append("roll")
        p = support[i+1:].sum(0)
        residual = p.sum()/mass.sum()-4*T*9810-(motion[-1,1]-motion[i,1])
        if abs(residual)>1e-5:
            status.append("gravity_balance")
        r["gravity_error_mm_s"] = residual
        r.update(S=S,step=steps,back=motion[-1,4]/4,forward=motion[-1,5]/4,
                 passed=bool(not status and min(steps)>0 and S>C["screen_S"]),
                 bend_range=np.ptp(bend[i:]),support=p/p.sum(),weight_ratio=p.sum()/(4*T*mass.sum()*9810),
                 window_score_min_mm=x[i:,-4:-2,1].mean(1).min())
    if code:
        end = 1+k//sub
        x,jn,jt,motion = x[:end],jn[:end],jt[:end],motion[:end]
        mass = a["view"]
        cm = np.einsum("tni,n->ti",x,mass)/mass.sum()
        bend,support = features(g,a,x,jn)
        r["stop_T"] = k/(FPC*sub)
    if len(x):
        d = OUT/"tracks"
        d.mkdir(parents=True,exist_ok=True)
        np.savez_compressed(d/(tag+".npz"),xy=x.astype("f4"),cm=cm,
                 ring=a["ring"],q=a["q"],tri=a["tri"],mass=mass,mag=a["mag"],
                 jn=jn.astype("f4"),jt=jt.astype("f4"),bend=bend,support=support,motion=motion)
    r["wall_s"] = time.perf_counter()-t
    save(output,r)
    print(tag, "S",r["S"],"back",r.get("back"),"status",status,
          "dt",round(dt*1e6,3),"us",round(r["wall_s"],2),"s",flush=True)
    return r
