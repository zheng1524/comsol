"""Offline verification of the locked trial, independent of time integration."""
import csv
from collections import Counter
from pathlib import Path
import numpy as np
import shapely as sh
from PIL import Image
from geometry import C,OUT,decode,baseline,read,save,birth,swap_test,integral,outline_all
from tracks import load
from search import plan,update
from mesh import mesh

def table(name,rows):
    with (OUT/name).open("w",encoding="utf-8-sig",newline="") as f:
        w = csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator="\n")
        w.writeheader()
        w.writerows(rows)

def validate():
    z,u,initial=birth()
    test=swap_test(z)
    assert initial["attempt"]==read(OUT/"preflight.json")["attempt"] and test["max_boundary_delta"]==0.
    a=mesh(u)
    zz=z.copy()
    zz[46]+=test["dx"]
    b=mesh(decode(zz))
    for k in ("v","q","tri","ring","vol"):
        assert np.array_equal(a[k],b[k])
    assert np.max(abs(a["mag"]-b["mag"]))>0
    runs={p.stem:read(p) for p in sorted((OUT/"runs").glob("*.json"))}
    assert Counter(r["mode"] for r in runs.values())==dict(std=56,half=4,fine=4)
    lock=read(OUT/"locked.json")
    rows=[]
    f=C["frames_per_T"]
    mass_error=cm_error=force_error=0.
    valid=0
    for tag,r in runs.items():
        g=baseline() if r["z"] is None else decode(r["z"])
        d=load(tag)
        if r["z"] is not None:
            assert min(g["coat"][i] for i in ("top","bottom","side","xy"))>=1-1e-9
            assert g["core_width"]==10 and min(g["cover_xy"],g["cover_z_lower"])>=1-1e-9
            assert sum(g["volumes"])+g["gel"]>6083.9999
            assert abs(g["gel"]-4680)<1e-6 and abs(sum(g["volumes"])-1404)<1e-6
            assert g["gap"]>=2 and (g["spans"]<=[50,16,16]).all()
        target=2382 if r["z"] is None else 9726
        mass_error=max(mass_error,abs(d["mass"].sum()-target))
        assert np.allclose(d["mag"].sum(1),g["volumes"],rtol=0,atol=1e-6)
        # Stored impulses are float32, rounded independently in the two axes.
        bound=d["jn"].astype(float)*r["mu"]
        assert np.all(bound>=0) and np.all(abs(d["jt"])<=bound*(1+2*np.finfo("f4").eps)+1e-12)
        assert sh.is_valid(sh.polygons(d["xy"][:,d["ring"]])).all()
        assert np.abs(np.linalg.norm(d["xy"][:,-4]-d["xy"][:,-3],axis=1)-18).max()<.002
        cm=np.einsum("tni,n->ti",d["xy"],d["mass"])/target
        cm_error=max(cm_error,abs(cm-d["cm"]).max())
        if not r["status"]:
            valid+=1
            assert len(cm)==8*f+1 and r["Jmin"]>.2 and r["pen_mm"]<=C["penetration_limit_mm"]
            assert r["rotation_deg"]<90 and r["clear_scan_mm"]>0
            steps=np.diff(d["cm"][4*f::f,0])
            assert np.allclose(steps,r["step"],atol=1e-11)
            assert abs(steps.mean()-r["S"])<1e-10
            assert abs(r["forward"]-r["back"]-r["S"])<1e-6
            assert abs(d["motion"][-1,4]/4-r["back"])<1e-10
            assert r["passed"]==(min(steps)>0 and r["S"]>.05)
            impulse=np.array([d["jt"][4*f+1:].sum(dtype=float),d["jn"][4*f+1:].sum(dtype=float)])/target
            impulse[1]-=9810*4*C["T_s"]
            force_error=max(force_error,max(abs(impulse-(d["motion"][-1,:2]-d["motion"][4*f,:2]))))
        else:
            assert r["S"] is None and r["status"]==["self_intersection"] and tag.startswith("H0_")
        rows.append(dict(tag=tag,mu=r["mu"],mode=r["mode"],status=",".join(r["status"]) or "valid",
                        passed=r["passed"],S=r["S"],**{"s"+str(i+1):s for i,s in enumerate(r.get("step",[None]*4))},
                        back=r.get("back"),forward=r.get("forward"),dt_us=r["dt_us"],nq=r["nq"],
                        solver_s=r["solver_s"],wall_s=r["wall_s"],Jmin=r["Jmin"],Jmax=r["Jmax"],
                        max_pen_mm=r["pen_mm"],gap_mm=r.get("window_score_min_mm"),stop_T=r.get("stop_T")))
    assert mass_error<1e-7 and cm_error<.00051 and force_error<.002
    table("scores.csv",rows)
    rounds=[]
    for k in range(1,13):
        jobs,plans=plan(k)
        for j,(p,inc) in enumerate(plans):
            e=p["env"]
            result=read(OUT/"rounds"/f"{e}{k:02}.json")
            pair=[runs[q[0]] for q in jobs[2*j:2*j+2]]
            assert all(np.allclose(r["z"],p[s],rtol=0,atol=1e-10) for r,s in zip(pair,("plus","minus")))
            trial=update(p,pair,inc)
            assert result["winner"]==trial["winner"] and np.allclose(result["after"],trial["after"])
            t=result["change"]
            rounds.append(dict(env=e,k=k,method=p["method"],p=result["tags"][0],m=result["tags"][1],
                      S_p=result["scores"][0],S_m=result["scores"][1],best=result["winner"],best_S=runs[result["winner"]]["S"],
                      center_S=runs[e+"12c"]["S"] if k==12 else None,
                      plus_dx=t["dcore"][0][0],plus_dy=t["dcore"][0][1],minus_dx=t["dcore"][1][0],
                      minus_dy=t["dcore"][1][1],dv_plus=t["dv"][0],dv_minus=t["dv"][1],
                      belly_max=t["belly_max"],top_max=t["top_max"],width_max=t["width_max"],
                      bay_dx=t["dbay"][0],bay_dy=t["dbay"][1]))
    table("rounds.csv",rounds)
    for e in "HL":
        g=decode(lock[e]["z"])
        save(OUT/"geometry"/(e+".json"),g)
        ids=["U0_"+e,e+"12c"]+[f"{e}{k:02}{j}" for k in range(1,13) for j in "pm"]
        winner=max((runs[t] for t in ids if not runs[t]["status"]),key=lambda r:r["S"])
        assert winner["tag"]==lock[e]["tag"] and winner["z"]==lock[e]["z"]
    for k,g in [("U0",u),("H0",baseline())]:
        save(OUT/"geometry"/(k+".json"),g)
    resolution={}
    for e in "HL":
        scores=[]
        for q in "HL":
            base=q+"best_"+e
            a,b,c=[runs[t] for t in [lock[q]["tag"] if q==e else base,base+"_half",base+"_fine"]]
            assert all(r["z"]==lock[q]["z"] and r["env"]==e and not r["status"] for r in (a,b,c))
            assert b["dt_us"]*2==a["dt_us"]==c["dt_us"] and 4*a["nq"]==c["nq"]
            scores.append([r["S"] for r in (a,b,c)])
        scores=np.array(scores)
        errors=np.max(abs(scores[:,1:]-scores[:,:1]),axis=1)
        diff=scores[0]-scores[1]
        resolution[e]=dict(S_H_then_L=scores,standard_margin=abs(diff[0]),errors=errors,
             sum_errors=sum(errors),same_rank=bool(min(diff)*max(diff)>0),
             resolved=bool(min(diff)*max(diff)>0 and abs(diff[0])>sum(errors)))
    timing=read(OUT/"initial.json")["batch_s"]+sum(read(t)["batch_s"] for t in (OUT/"timing").glob("*.json"))
    for p in (OUT/"figures").glob("*.png"):
        with Image.open(p) as im:
            im.verify()
    with Image.open(OUT/"figures"/"motion.gif") as im:
        assert im.n_frames==97 and im.size==(1120,626)
        for k in range(im.n_frames):
            im.seek(k)
            im.load()
    info=dict(valid=valid,standard=56,checks=8,solver_s=sum(r["solver_s"] for r in runs.values()),
              batch_s=timing,mass_error_mg=mass_error,cm_error_mm=cm_error,impulse_error_mm_s=force_error,
              resolution=resolution)
    save(OUT/"audit.json",info)
    print(info)

if __name__=="__main__":
    validate()
