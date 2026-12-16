"""Paired, replayable experiment. Re-evaluate every center from a new model.
Pilot and formal samples are disjoint. Use from the experiment directory."""
from pathlib import Path
import argparse,json,time,sys,hashlib,os
import numpy as np
from solve import HERE,case,digest,NOM,ZERO
from batch import parallel,run
from spsa import replay,scenarios
from geometry import feasible,audit
from mesh import build,moments

def save(p,data):
    p.parent.mkdir(parents=True,exist_ok=True)
    tmp=p.with_suffix(".tmp")
    tmp.write_text(json.dumps(data,indent=2,allow_nan=False,ensure_ascii=False),encoding="utf8")
    tmp.replace(p)

def load(p):
    return json.loads(p.read_text("utf8"))

def must(ok,msg):
    if not ok:raise RuntimeError(msg)

def preflight(root):
    def entry(batch,name=None):
        return next(r for r in load(root/"local"/batch/"records.json") if r["id"]==(name or batch))
    strip,slider,off=[entry("controls",k) for k in ("strip","slider","off")]
    free=entry("baseline","free")
    base=entry("baseline","zero")
    must(strip["max_torque_error"]<.01 and strip["max_dx_mm"]<1e-7,"strip")
    must(abs(slider["rest_mm_s"])<.001 and abs(slider["creep_mm_s"])<.25
        and slider["slide_mm_s"]>100 and slider["friction_work_J"]<0 and
        abs(slider["high_friction_weight"]-.35)<.01,"slider")
    must(abs(off["S"])<1e-4 and abs(off["support_weight"]-1)<.02 and free["max_dx_mm"]<1e-6,"control")
    check=[entry(k) for k in ["repeat","half","mesh","long"]]
    for r in [base]+check:
        must(r["status"]=="stable" and abs(r["S"]-base["S"])<=max(.05,.20*abs(base["S"]))
             and abs(r["balance_residual"])<.05 and r["max_friction_power_W"]<=1e-12,
             "unverified baseline: "+r["id"])
    delta=max(abs(r["S"]-base["S"]) for r in check)
    return dict(scale=base["S"],delta=delta,threshold=max(2*delta,1e-5))

def demo(root,opts):
    rules=preflight(root)
    pm=load(HERE/"pair.json")
    pair=parallel(pm,2,**opts)
    p=replay([],rules["scale"],rules["threshold"],feasible,"N",rounds=1)["next"]
    for rr,side in zip(pair,["plus","minus"]):
        must(rr["z"]==p[side] and rr["xi"]==p["xi"] and rr["Q"] is not None,"bad demo pair")
    qp,qm=[r["Q"] for r in pair]
    row=replay([(qp,qm)],rules["scale"],rules["threshold"],feasible,"N",rounds=1)["updates"][0]
    # An independent calculation for this unclipped, feasible initial center.
    step=(qp-qm)*np.array(p["delta"])*.04/(2*.08*rules["scale"])
    step*=min(1,.1/max(1e-30,max(abs(step))))
    must(np.allclose(row["after"],step,rtol=0,atol=2e-14),"independent demo arithmetic")
    must(np.all(np.abs(step[:6])>0) and not any(step[6:]),"no joint motion")
    save(root/"results"/"demo.json",dict(**rules,update=row,independent=step.tolist()))
    print("demo",rules,step,flush=True)
    r=run("updated",[case("updated",row["after"],group="pre",t=1,seed=23,env_id="nominal",side="center")],**opts)[0]
    must(r["S"] is not None,"center solve incomplete")

def fingerprint():
    return {n:digest(HERE/n) for n in ["Crawl.java.in","solve.py","geometry.py","mesh.py","evaluate.py",
        "spsa.py","scenarios.json","batch.py","pilot.py","FROZEN.md","protocol.json"]}

def formal(root,opts,stop,stage):
    plan=load(HERE/"protocol.json");seed=plan["seed"];groups=plan["methods"]
    n=plan["rounds"];workers=plan["workers"];rules=preflight(root)
    demo_data=load(root/"results"/"demo.json")
    must(load(root/"local"/"updated"/"records.json")[0]["S"] is not None,"missing demo center")
    must(all(abs(rules[k]-demo_data[k])<1e-12 for k in rules),"demo revision")
    lock=root/"results"/"lock.json"
    if not lock.exists():save(lock,dict(files=fingerprint(),rules=rules))
    locked=load(lock)
    must(locked["files"]==fingerprint() and locked["rules"]==rules,"solver/scoring or protocol revision")
    pairs={g:[] for g in groups}
    def state(g):
        return replay(pairs[g],rules["scale"],rules["threshold"],feasible,g,seed,rounds=n)
    def persist():
        save(root/"results"/"history.json",{g:state(g) for g in groups})
    # Interleave groups through a shared FIFO pool. No use of other groups'
    # scores. Queue the next pair for a group only once both scores exist.
    from concurrent.futures import ThreadPoolExecutor
    with ThreadPoolExecutor(max_workers=workers) as pool:
        def queue(g):
            p=state(g)["next"]
            if p["plus"] is None:return []
            must(p["plus"]!=p["minus"],"identical endpoints")
            fut=[]
            for side in ("plus","minus"):
                name=f"{g}{p['t']:02}_{side}"
                job=case(name,p[side],p["xi"],group=g,seed=seed,side=side,
                     **{k:p[k] for k in ("t","env_id","delta","c","probe","active","action")})
                fut.append(pool.submit(run,name,[job],**opts))
            return fut
        todo={g:queue(g) for g in groups} if stop>0 else {}
        for t in range(1,min(n,stop)+1):
            print("round",t,time.strftime("%H:%M:%S"),flush=True)
            for g in groups:
                scores=tuple(f.result()[0]["Q"] for f in todo[g]) or (None,None)
                pairs[g].append(scores)
                if t<min(n,stop):todo[g]=queue(g)
                persist()
    if stop<n or stage=="train":return
    centers={"B":ZERO,**{g:state(g)["center"] for g in groups}}
    save(root/"results"/"centers.json",centers)
    # No further center updates below this line. Review from cold, including B.
    jobs={}
    for env in ["nominal","low","high","H1","H2","H3"]:
        xi=(scenarios()["common"]|scenarios()["holdout"])[env]
        for g,z in centers.items():
            name=g+"_"+env
            jobs[name]=[case(name,z,xi,group=g,seed=seed,env_id=env,side="review")]
    for test,config in [("repeat",{}),("half",dict(sub=4)),("mesh",dict(fine=1)),("long",dict(cycles=8))]:
        for g in groups:
            name=g+"_"+test
            jobs[name]=[case(name,centers[g],group=g,seed=seed,env_id="nominal",side="audit",**config)]
    parallel(jobs,workers,**opts)

if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("stage",choices=["demo","train","full"])
    p.add_argument("--folder",type=Path,default=HERE)
    p.add_argument("--resume",action="store_true")
    p.add_argument("--until",type=int,default=100)
    a=p.parse_args();root=a.folder.resolve()
    opts=dict(root=root/"local",out=root/"results",resume=a.resume)
    if a.stage=="demo":demo(root,opts)
    else:formal(root,opts,a.until,a.stage)
