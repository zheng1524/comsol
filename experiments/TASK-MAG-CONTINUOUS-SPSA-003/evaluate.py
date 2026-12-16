"""Uniform reader of native COMSOL state. All units converted here, never
advance dynamics in Python. Failed jobs do not receive a substitute score."""
from pathlib import Path
import json,sys,hashlib,re
import numpy as np
from solve import HERE,case,fields,execute,digest
from mesh import moments
from geometry import audit,TARGET,RHO

def check(ok,why):
    if not ok: raise ValueError(why)

def strain(xy,q,k):
    # Q1 is affine along each edge. Evaluate the deformation gradient at all
    # four reference corners of each element (sample check, not an enclosure).
    if len(xy)>65:
        rows=[strain(np.concatenate((xy[:1],xy[i:i+64])),q,k) for i in range(1,len(xy),64)]
        return {key:(min if key=="min_J" else max)(r[key] for r in rows) for key in rows[0]}
    lo=100.;hi=0.;peak=0.
    for i in range(4):
        a,b,c=q[:,i],q[:,(i+1)%4],q[:,(i-1)%4]
        D=np.stack([xy[:,b]-xy[:,a],xy[:,c]-xy[:,a]],axis=-1)
        F=D@np.linalg.inv(D[0])
        J=F[...,0,0]*F[...,1,1]-F[...,0,1]*F[...,1,0]
        tr=np.sum(F*F,axis=(-1,-2))
        large=np.sqrt(.5*(tr+np.sqrt(np.maximum(0.,tr*tr-4*J*J))))
        lo=min(lo,J.min());hi=max(hi,large.max())
        if (k>=3).any():
            peak=max(peak,np.maximum(large-1,1-J/large)[:,k>=3].max())
    return dict(min_J=lo,max_stretch=hi,max_module_strain=peak)

def decode(c,block,path,penalty=.05):
    x,q,k,b=fields(c)
    lines=block.splitlines()
    data=np.array([line.split()[2:] for line in lines if line.startswith(b"S3 DATA ")],float)
    nodes=np.array([line.split()[2:] for line in lines if line.startswith(b"S3 NODE ")],float)
    T=c["period"];f=c["fpc"];n=(4+c["cycles"])*f+1
    check(data.shape==(n,28) and nodes.shape==(n,1+2*len(x)),"frame count")
    check(np.isfinite(data).all() and np.isfinite(nodes).all(),"nonfinite")
    t=data[:,0]
    check(np.array_equal(nodes[:,0],np.arange(n)) and np.allclose(t,np.arange(n)*T/f,atol=1e-10,rtol=0.),"time grid")
    xy=x+nodes[:,1:].reshape(n,2,len(x)).transpose(0,2,1)
    check(np.allclose(xy[0],x,atol=1e-10,rtol=0.),"initial condition")
    com=1000*data[:,2:4]/data[:,1:2]
    normal=data[:,23:25]*.003
    vel=data[:,4:6]/data[:,1:2]
    mg=data[0,1]*.003*9.81
    actual=moments(x,q,k)
    ref=audit(c["z"],c["A"]) if c["mode"]=="robot" else None
    gs_sum=0.
    for j,name in enumerate(TARGET):
        V=data[0,8+j]*3e6
        if name not in actual:
            check(abs(V)<1e-10,"spurious material")
            continue
        C=data[0,[12+j,16+j]]*3e9/V
        m=actual[name]
        check(abs(V-m["volume_mm3"])<1e-6 and np.max(abs(C-m["centroid_mm"]))<1e-6,"wrong domain")
        if ref:
            check(abs(V/TARGET[name]-1)<.005 and np.max(abs(C-ref["centroid_mm"][name]))<.015,"geometry error")
        m.update(comsol_volume_mm3=V,comsol_centroid_mm=C.tolist())
        gs_sum+=m["mass_mg"]*[12000*c["xi"][1],18000*c["xi"][2],c["load"],c["load"]][j]/2.6
    check(abs(data[0,1]*3000-sum(r["mass_mg"] for r in actual.values()))<1e-5,"mass error")
    check(abs(data[0,22]*3000/gs_sum-1)<1e-7,"stiffness assignment")
    check(np.ptp(data[:,1])<1e-10,"reference mass not constant")
    if ref:check(np.max(abs(com[0]-ref["com_mm"]))<.015,"reference COM")
    X=x[b,0]
    def band(where):return xy[:,b[where]].mean(axis=1)
    l=band(X<=X.max()*.15);r=band(X>=X.max()*.85);middle=band(abs(X-X.max()/2)<=.06*X.max())
    arch=middle[:,1]-.5*(l[:,1]+r[:,1])
    span=r[:,0]-l[:,0]
    pose=[]
    for j in [3,4]:
        if np.any(k==j):
            ids=np.unique(q[k==j]);u=x[ids,0]
            left=xy[:,ids[u==u.min()]].mean(1);right=xy[:,ids[u==u.max()]].mean(1)
            a=right-left
            pose.append(np.c_[.5*(left+right),np.rad2deg(np.arctan2(a[:,1],a[:,0]))])
    path.parent.mkdir(parents=True,exist_ok=True)
    np.savez_compressed(path,z=c["z"],A=c["A"],xy=xy,cells=q,kind=k,t=t,com=com,
        normal=normal,arch=arch,period=T,fpc=f,data=data,pose=np.array(pose),bottom=b)
    out=dict(material=actual,mesh_nodes=len(x),mesh_quads=len(q),mass_mg=mg/9.81*1e6,
        reference_com_mm=com[0].tolist(),raw_sha256=digest(path),mr_moment_Am2=(data[0,20:22]*.003).tolist(),
        max_dx_mm=np.max(abs(com[:,0]-com[0,0])),max_penetration_mm=max(0.,-xy[:,:,1].min()),
        max_friction_power_W=.003*data[:,26].max(),friction_work_J=.003*np.trapezoid(data[:,26],t),
        **strain(xy,q,k))
    if c["mode"]=="strip":
        # No ground on the free strip. Its vertical origin has no contact meaning.
        out.update(max_penetration_mm=None,max_friction_power_W=None,friction_work_J=None)
        torque=.003*np.gradient(data[:,6],t,edge_order=2)
        nominal=.003*.008*.001*55000*.0001
        return out|dict(status="control",theory_Nm=nominal,torque_Nm=torque[::f//4].tolist(),
            max_torque_error=np.max(abs(torque-nominal*np.sin(2*np.pi*t/T)))/nominal,
            max_balance_error=np.max(abs(torque-data[:,7]*.003))/nominal)
    Fn=normal.sum(1)
    out.update(settle_support_weight=np.trapezoid(Fn[f:2*f+1],t[f:2*f+1])/T/mg)
    if c["mode"]=="slider":
        return out|dict(status="control",rest_mm_s=vel[2*f-1,0]*1000,
            creep_mm_s=vel[3*f-1,0]*1000,slide_mm_s=vel[-1,0]*1000,
            low_friction_weight=-.003*data[3*f-1,25]/mg,high_friction_weight=-.003*data[-1,25]/mg)
    start=4*f
    score=slice(start,None)
    steps=np.diff(com[start::f,0]);S=steps.mean()
    spread=np.ptp(steps);tol=max(.08,.35*abs(S))
    imp=(normal[start:-1]+normal[start+1:])*.5*T/f
    total=imp.sum(1)
    air=total<1e-4*mg*T/f
    front=np.divide(imp[:,1],total,out=np.full_like(total,.5),where=~air).reshape(-1,f)
    low,high=front.min(1),front.max(1)
    amp=np.array([np.ptp(arch[j:j+f+1]) for j in range(start,n-1,f)])
    support=(low<.4)&(high>.6)
    recoil=np.maximum(-np.diff(com[score,0]),0.).reshape(-1,f).sum(1)
    V=max(0.,spread/tol-1)+np.mean(np.maximum(low-.4,0)/.4+np.maximum(.6-high,0)/.4+np.maximum(.05-amp,0)/.05)
    Q=S-max(.05-S,0)-penalty*V
    reasons=[msg for msg,test in (("flight",air.any()),("span",span.min()<5),("module",out["max_module_strain"]>.1),
        ("penetration",out["max_penetration_mm"]>.05),("stretch",out["max_stretch"]>1.8),
        ("J",out["min_J"]<.2),("turnover",np.max(np.abs(np.array(pose)[:,:,2]))>65)) if test]
    status="physical_failure" if reasons else ("stable" if support.all() and min(amp)>=.05 and
            min(steps)>0 and S>.05 and spread<=tol else "slow_or_unstable")
    return out|dict(status=status,reasons=reasons,steps_mm=steps.tolist(),S=S,cumulative_mm=steps.sum(),
        spread_mm=spread,recoil_mm=recoil.tolist(),min_span_mm=span.min(),flight_intervals=int(air.sum()),
        support_cycles=int(support.sum()),front_min=low.tolist(),front_max=high.tolist(),arch_amp_mm=amp.tolist(),
        impulse_Ns=imp.reshape(-1,f,2).sum(1).tolist(),V=V,Q=None if reasons else Q,
        load_angle_max_deg=np.max(abs(np.array(pose)[:,:,2]),axis=1).tolist(),
        support_weight=total.sum()/(mg*T*c["cycles"]),
        balance_residual=(total.sum()/(mg*T*c["cycles"])-1-(vel[-1,1]-vel[start,1])/(9.81*T*c["cycles"])))

def ingest(d,out=HERE/"results"):
    d=Path(d); info=json.loads((d/"timing.json").read_text())
    configs=json.loads((d/"input.json").read_text())
    raw=(d/"batch.log").read_bytes() if (d/"batch.log").exists() else b""
    blocks={b.splitlines()[0].strip().decode():b for b in raw.split(b"S3 BEGIN ")[1:]}
    records=[]
    for c in configs:
        name=c["id"]; block=blocks.get(name,b"")
        rec=c|dict(batch=d.name,log=str(d/"batch.log"),model_sha256=info["model_sha256"],
          source_sha256=info["source_sha256"],solve_attempt=int(b"S3 START " in block),
          status="numerical_failure",Q=None,S=None)
        for key,field in [("mesh_s","mesh_s"),("START","setup_s"),("SOLVED","solve_s"),("DONE","read_s")]:
            m=re.search(rb"\b"+key.encode()+rb" ([0-9.eE+-]+)",block)
            if m:rec[field]=float(m[1])
        try:
            check("read_s" in rec,"no completion marker")
            rec.update(decode(c,block,out/"raw"/(name+".npz")))
        except Exception as exc:
            rec["error"]=str(exc)
            if "read_s" in rec:rec["status"]="read_error"
        records.append(rec)
        print(name,rec["status"],rec.get("error",""),rec.get("S"),rec.get("steps_mm"),rec.get("support_cycles"),
            rec.get("max_penetration_mm"),rec.get("support_weight"),flush=True)
    (d/"records.json").write_text(json.dumps(records,allow_nan=False,indent=2))
    return records

def evaluate(z,xi,solver_config):
    cfg=dict(solver_config)
    name=cfg.pop("id")
    d=execute(name,[case(name,z,xi,**cfg)])
    return ingest(d)[0]

if __name__=="__main__":
    for arg in sys.argv[1:]:ingest(HERE/"local"/arg)
