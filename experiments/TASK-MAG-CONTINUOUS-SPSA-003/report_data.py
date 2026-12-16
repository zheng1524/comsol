"""Rebuild paired comparisons and resource totals using the portable archive only."""
from pathlib import Path
import csv,json,statistics as stat
from datetime import datetime
import numpy as np
from collect import write_csv
from solve import HERE
from pilot import must,load

OUT=HERE/"results"
GROUPS="BAFDN"
ENVS=["nominal","low","high","H1","H2","H3"]
def table(name):
    with (OUT/name).open(encoding="utf8",newline="") as f:return list(csv.DictReader(f))

def main():
    rows=[json.loads(s) for s in (OUT/"evaluations.jsonl").read_text("utf8").splitlines()]
    db={r["id"]:r for r in rows}
    hist=load(OUT/"history.json")
    centers=load(OUT/"centers.json")
    cost=table("cost.csv")
    times=[];pairs=[];scores=[];decisions=[];training=[]
    for group in GROUPS:
        rr=[db[group+"_"+e] for e in ENVS]
        z=centers[group]
        for r in rr:must(r["z"]==z and r["phase"]=="review","final design")
        for split,sub in [("common",rr[:3]),("holdout",rr[3:])]:
            stable=[r for r in sub if r["status"]=="stable"]
            scores.append(dict(group=group,split=split,n=len(sub),stable=len(stable),
                    resolved_S_mm_per_cycle=[r["S"] for r in sub if r["S"] is not None],
                    stable_mean_mm=stat.mean(r["S"] for r in stable) if stable else None,
                    minimum_mm=min((r["S"] for r in sub if r["S"] is not None),default=None)))
        if group!="A":
            for env in ENVS+["repeat","half","mesh","long","quarter"]:
                a=db["A_"+env]
                name=env if group=="B" and env in ["repeat","half","mesh","long"] else group+"_"+env
                b=db[name]
                both=a["status"]==b["status"]=="stable"
                must(a["xi"]==b["xi"] and a["sub"]==b["sub"] and a["cycles"]==b["cycles"] and a["fine"]==b["fine"],"unpaired comparison")
                diff=a["S"]-b["S"] if a["S"] is not None and b["S"] is not None else None
                pairs.append(dict(other=group,condition=env,split="common" if env in ENVS[:3] else "holdout" if env in ENVS else "check",
                              A_id=a["id"],other_id=name,A_mm=a["S"],other_mm=b["S"],both_stable=both,
                              A_minus_other_mm=diff,stable_diff_mm=diff if both else None))
        if group=="B":continue
        u=hist[group]["updates"]
        endpoints=[r for r in rows if r["phase"]=="train" and r["group"]==group]
        training.append(dict(group=group,slots=len(endpoints),started=sum(r["solve_attempt"] for r in endpoints),
            scored=sum(r["Q"] is not None for r in endpoints),weak_pairs=sum(bool(e["weak"]) for e in u if e["gradient"] is not None),
            updated=sum(e["reason"]=="updated" for e in u),invalid_rounds=[e["t"] for e in u if e["reason"]=="invalid_pair"],
            rejected_radii=sum(e["rejected_radii"] for e in u),rejected_steps=sum(e["rejected_steps"] for e in u),
            final_dimensions=len(u[-1]["active"]),final_z=z))
        for e in u:
            if not e["evidence"]:continue
            for d in e["evidence"]["stats"]:
                decisions.append(dict(group=group,round=e["t"],coefficient=["m2","h2","t2"][d["i"]-6],
                     **d,estimated_abs_diff_mm=d["estimate"]*e["scale"],threshold_mm=e["threshold"],
                     sign_cosines=e["evidence"]["sign_audit"],decision=e["action"]))
    for stage in ["preflight","A","F","D","N","review","audit","extra","total"]:
        sub=[r for r in cost if stage=="total" or (r["group"] if r["phase"]=="train" else r["phase"])==stage]
        totals={k:sum(float(r[k] or 0) for r in sub) for k in ["slots","forwards","converged","readable","physical_fail",
                    "geometry_s","compile_s","batch_s","mesh_s","setup_incl_mesh_s","integrate_s","read_s","save_s_cli","wall_s"]}
        times.append(dict(stage=stage,batches=len(sub),begin=min(r["begin"] for r in sub),end=max(r["end"] for r in sub),**totals))
    for filename,items in [("paired.csv",pairs),("group_scores.csv",scores),("screening.csv",decisions),
                           ("training_summary.csv",training),("cost_summary.csv",times)]:
        write_csv(OUT/filename,items)
    for g in GROUPS:
        r=db[g+"_nominal"]
        s=[item["stable_mean_mm"] for item in scores if item["group"]==g]
        print(g,"average",*np.round(s,7),"recoil, gross forward, relative gain",
              round(stat.mean(r["recoil_mm"]),6),round(r["S"]+stat.mean(r["recoil_mm"]),6),
              round(100*(r["S"]/db["B_nominal"]["S"]-1),2))
        if g!="A":
            print(" A minus",g,*[round(stat.mean(v["stable_diff_mm"] for v in pairs if v["other"]==g and v["split"]==s and v["both_stable"]),7) for s in ["common","holdout"]])
    for r in times:print(r["stage"],r["begin"][-8:],r["end"][-8:],*[round(r[k]/60,2) for k in ["compile_s","integrate_s","read_s","wall_s"]])
    print("screen",[(v["group"],v["coefficient"],round(v["estimated_abs_diff_mm"],6),v["agreement"],v["reject"]) for v in decisions])
    print("nominal extra check",[(g,round(db[g+"_quarter"]["S"]-db[g+"_nominal"]["S"],6)) for g in GROUPS])

if __name__=="__main__":main()
