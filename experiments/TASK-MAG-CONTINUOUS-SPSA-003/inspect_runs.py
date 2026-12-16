"""Independent checks on saved trajectories. Does not change any score."""
import argparse,json,csv
from pathlib import Path
import numpy as np
from audit_nodes import audit
from collect import write_csv
from solve import HERE, digest
from geometry import TARGET

def moment(z):
    # Integrate the exact smooth magnetic domain, independent of the Q1 mesh.
    s=np.linspace(0.,1.,8193)
    c=np.cos(np.pi*s)
    m=4/3+.30*z[0]*c+.20*z[6]*(2*c*c-1)
    angle=np.pi/2*(1+np.tanh((2*s-1)/.12)/np.tanh(1/.12))
    angle+=np.deg2rad(15*z[2]+25*z[3]*c+15*z[8]*(2*c*c-1))
    return 55000*3*24*1e-9*np.trapezoid(m*np.array([np.cos(angle),np.sin(angle)]),s,axis=1)

def longest(signal):
    transitions=np.diff(np.r_[0,signal,0])
    return int((np.flatnonzero(transitions==-1)-np.flatnonzero(transitions==1)).max(initial=0))

def details(path,r):
    with np.load(path,allow_pickle=False) as a:
        f=int(a["fpc"]);fn=a["normal"][4*f:];t=a["t"][4*f:]
        assert np.array_equal(a["z"],r["z"]) and f==r["fpc"]
    w=r["mass_mg"]*9.81e-6
    j=(fn[:-1]+fn[1:])*.5
    front=np.divide(j[:,1],j.sum(1),out=np.full(len(j),.5),where=j.sum(1)>1e-4*w).reshape(-1,f)
    ref=moment(r["z"])
    referr=float(np.linalg.norm(ref-r["mr_moment_Am2"]))
    soft=r["material"]
    vols=max(abs(soft[m]["comsol_volume_mm3"]/v-1) for m,v in TARGET.items())
    low=[longest(b<.40) for b in front]
    high=[longest(b>.60) for b in front]
    return dict(id=r["id"],group=r["group"],phase=r["phase"],env=r["env_id"],status=r["status"],
                max_rel_volume_error=vols,profile_sample_mm=r["profile_error_sample_mm"],
                exact_moment_Am2=ref.tolist(),solver_moment_Am2=r["mr_moment_Am2"],
                abs_moment_error_Am2=referr,moment_error_over_MrV=referr/(55000*96e-9),
                min_load_over_weight=fn.sum(1).min()/w,zero_support_frames=int(np.sum(fn.sum(1)<1e-4*w)),
                min_interval_load_over_weight=j.sum(1).min()/w,
                frames_per_cycle=f,longest_rear_per_cycle=low,longest_front_per_cycle=high,
                min_rear_duration_ms=min(low)*1000*r["period"]/f,min_front_duration_ms=min(high)*1000*r["period"]/f,
                min_cycle_arch_mm=min(r["arch_amp_mm"]),sampled_support_over_weight=r["support_weight"],
                scoring_window_s=t[-1]-t[0])

def main(root):
    out=root/"results"
    rows=[json.loads(s) for s in (out/"evaluations.jsonl").read_text("utf8").splitlines()]
    details_table=[];nodes=[]
    for r in rows:
        if "log_sha256" in r and digest(root/r["log"])!=r["log_sha256"]:
            raise RuntimeError("changed log "+r["id"])
        if "raw" not in r or r["mode"]!="robot":continue
        raw=root/r["raw"]
        nodes.append(audit(raw,r["kn"]))
        details_table.append(details(raw,r))
    write_csv(out/"node_audit.csv",nodes)
    write_csv(out/"field_checks.csv",details_table)
    if not nodes or any(row["spatial_integrals"]!="pass" for row in nodes):
        raise SystemExit("spatial integral mismatch")
    print("Checked",len(nodes),"robot archives")
    for field in ["max_rel_volume_error","moment_error_over_MrV","profile_sample_mm"]:
        print(field,max((r[field],r["id"]) for r in details_table))
    chosen=[r for r in details_table if r["status"]=="stable"]
    for field in ["min_load_over_weight","min_rear_duration_ms","min_front_duration_ms"]:
        print("stable",field,min((r[field],r["id"]) for r in chosen))

if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--folder",type=Path,default=HERE)
    main(ap.parse_args().folder.resolve())
