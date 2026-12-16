"""Audit the public evidence. --local also checks every node and MPH archive hash."""
from pathlib import Path
import argparse,json,gzip,csv,collections,math
import numpy as np
from pilot import load,HERE,must,fingerprint
from solve import digest,case,generate,ZERO,NOM
from geometry import feasible,profiles
from spsa import replay,scenarios,generate as manifest

AUDITS = {"repeat": {}, "half": {"sub":4}, "mesh": {"fine":1}, "long": {"cycles":8}}

def expect(r, **values):
    for k,v in values.items():
        must(k in r and r[k]==v, f"{r['id']}: mismatched {k}")

def score(r):
    """Reconstruct the frozen status and Q without importing the scoring routine."""
    name=r["id"]
    if r["status"] in ("numerical_failure","read_error","geometry_rejected","control"):
        expect(r,S=None,Q=None)
        if r["status"]=="control":must(r["mode"] in ("strip","slider"),"control "+name)
        return
    expect(r,mode="robot",solve_attempt=1)
    n=r["cycles"]
    step,lo,hi,arch=(r[k] for k in ("steps_mm","front_min","front_max","arch_amp_mm"))
    must(n>0 and all(len(a)==n and all(map(math.isfinite,a)) for a in (step,lo,hi,arch)),
         "cycle data "+name)
    S=math.fsum(step)/n
    spread=max(step)-min(step)
    limit=max(.08,.35*abs(S))
    switch=sum(l<.4 and h>.6 for l,h in zip(lo,hi))
    V=max(0,spread/limit-1)+math.fsum(
        max(0,l-.4)/.4+max(0,.6-h)/.4+max(0,.05-a)/.05
        for l,h,a in zip(lo,hi,arch))/n
    reasons=[k for k,failed in (
        ("flight",r["flight_intervals"]>0),("span",r["min_span_mm"]<5),
        ("module",r["max_module_strain"]>.10),("penetration",r["max_penetration_mm"]>.05),
        ("stretch",r["max_stretch"]>1.8),("J",r["min_J"]<.2),
        ("turnover",max(r["load_angle_max_deg"])>65)) if failed]
    stable=switch==n and min(arch)>=.05 and min(step)>0 and S>.05 and spread<=limit
    status="physical_failure" if reasons else ("stable" if stable else "slow_or_unstable")
    expect(r,status=status,reasons=reasons,support_cycles=switch)
    numbers=dict(S=S,V=V,spread_mm=spread,cumulative_mm=S*n)
    if reasons:expect(r,Q=None)
    else:numbers["Q"]=S-max(0,.05-S)-.05*V
    for key,value in numbers.items():
        must(r[key] is not None and math.isclose(value,r[key],abs_tol=1e-13,rel_tol=1e-13),
             f"{name}: bad {key}")

def trace(r,rows):
    """Check recorded cycle diagnostics against the portable COMSOL trace."""
    name=r["id"]; f=r["fpc"]; h=r["period"]/f
    data=np.asarray(rows,float)
    must(data.shape==((4+r["cycles"])*f+1,5),"trace length "+name)
    t,x,rear,front,arch=data.T
    must(np.allclose(t,h*np.arange(len(t)),rtol=0,atol=1e-10),"time grid "+name)
    steps=np.diff(x[4*f::f])
    must(max(abs(steps-r["steps_mm"]))<2e-10 and abs(steps.mean()-r["S"])<2e-10,
         "signed step from trace "+name)
    force=np.column_stack((rear,front))[4*f:]
    impulses=.5*h*(force[1:]+force[:-1])
    total=impulses.sum(axis=1)
    air=total<1e-4*r["mass_mg"]*1e-6*9.81*h
    ratio=np.divide(impulses[:,1],total,out=np.full_like(total,.5),where=~air).reshape(-1,f)
    expect(r,flight_intervals=int(air.sum()))
    checks=dict(front_min=ratio.min(1),front_max=ratio.max(1),
                impulse_Ns=impulses.reshape(-1,f,2).sum(1),
                arch_amp_mm=[np.ptp(arch[i:i+f+1]) for i in range(4*f,len(x)-1,f)],
                recoil_mm=np.maximum(0,-np.diff(x[4*f:])).reshape(-1,f).sum(1))
    for key,val in checks.items():
        must(np.allclose(val,r[key],rtol=1e-11,atol=2e-10),f"{name}: trace {key}")

def preflight_inputs(db,u):
    # Control cases have distinct clocks or a disabled force. Half-step checks
    # change substeps only. Sampling and penalty double the export frequency.
    configs={"zero":{}, "free":{"xi":[0,1,1,1]}, "off":{"xi":[.35,1,1,0]},
             "strip":{"mode":"strip"}, "slider":{"mode":"slider"}, **AUDITS,
             "sampling":{"fpc":120,"sub":1}, "penalty":{"fpc":120,"sub":1,"kn":4e7},
             "stiff":{"load":1.2e7}}
    for name,kw in configs.items():
        if name in db:
            expect(db[name],phase="preflight",**case(name,**kw))
    for side in ("plus","minus"):
        for suffix,sub in (("",2),("_half",4)):
            name="pre_"+side+suffix
            if suffix and name not in db:continue
            expect(db[name],phase="preflight",side=side,**case(name,u[side],sub=sub),
                   **{k:u[k] for k in ("seed","t","env_id","active","probe","c","delta")})
    expect(db["updated"],phase="preflight",env_id="nominal",side="center",
           **case("updated",u["after"]))

def endpoint(r,g,u,side):
    key=f"{g}{u['t']:02}_{side}"
    expect(r,id=key,phase="train",group=g,side=side,
           **{k:u[k] for k in ("seed","t","env_id","xi","probe","active","delta","c")})
    if u[side] is None:
        expect(r,z=u["z"],status="geometry_rejected",solve_attempt=0,Q=None,S=None)
    else:
        expect(r,batch=key,action=u["action"],**case(key,u[side],u["xi"]))
        must(r["status"]!="geometry_rejected","submitted endpoint "+key)

def review_inputs(db,centers,plan,streams):
    must(set(centers)=={"B",*plan["methods"]} and centers["B"]==ZERO,"review groups/seed")
    must(set(plan["baseline_audit_reused_from"])==set(AUDITS),"baseline checks")
    for g,z in centers.items():
        for env,xi in (streams["common"]|streams["holdout"]).items():
            name=g+"_"+env
            expect(db[name],phase="review",side="review",group=g,seed=plan["seed"],
                   batch=name,env_id=env,**case(name,z,xi))
        for check,kw in AUDITS.items():
            if g=="B":
                expect(db[check],phase="preflight",env_id="nominal",**case(check,z,NOM,**kw))
            else:
                name=g+"_"+check
                expect(db[name],phase="audit",side="audit",group=g,seed=plan["seed"],
                       batch=name,env_id="nominal",**case(name,z,NOM,**kw))

def verify(root=HERE,local=False,partial=False):
    out=root/"results";lock=load(out/"lock.json")
    must(lock["files"]==fingerprint(),"changed sources")
    plan=load(HERE/"protocol.json")
    rows=[json.loads(s) for s in (out/"evaluations.jsonl").read_text(encoding="utf8").splitlines()]
    db={r["id"]:r for r in rows}
    must(len(rows)==len(db),"nonunique IDs")
    rules=lock["rules"]
    streams=scenarios()
    must(streams==manifest() and streams["common"]["nominal"]==NOM,"different streams")
    for r in rows:
        score(r)
        if r["status"]!="geometry_rejected":
            expect(r,model_sha256=lock["files"]["Crawl.java.in"])
    base=db["zero"]
    delta=max(abs(db[n]["S"]-base["S"]) for n in ["repeat","half","mesh","long"])
    must(rules==dict(scale=base["S"],delta=delta,threshold=max(2*delta,1e-5)),"baseline rules")
    must(generate([case("extend",[0.]*6)])==generate([case("extend",[0.]*9)]),"inheritance")
    u=load(out/"demo.json")["update"];p,m=db["pre_plus"],db["pre_minus"]
    preflight_inputs(db,u)
    must(u==replay([(p["Q"],m["Q"])],rules["scale"],rules["threshold"],feasible,
                   "N",plan["seed"],rounds=1)["updates"][0],"demo replay")
    d=(p["Q"]-m["Q"])*np.array(u["delta"])*.04/(2*.08*base["S"])
    d=d*min(1.,.1/max(1e-15,np.max(abs(d))))
    must(np.allclose(d,db["updated"]["z"],rtol=0,atol=1e-13),"first update")
    x=np.linspace(0,24,1001)
    for y1,y2 in zip(np.stack(profiles(p["z"],x))[1:],np.stack(profiles(m["z"],x))[1:]):
        must(np.max(abs(y1-y2))>.001,"inactive perturbation")
    hist=load(out/"history.json")
    reviewed=load(out/"centers.json") if not partial else {}
    must(set(hist)==set(plan["methods"]),"method list")
    checked=set()
    for g in plan["methods"]:
        pairs=[]
        updates=hist[g]["updates"]
        for u in updates:
            t=u["t"];scores=[]
            if partial and any(f"{g}{t:02}_{side}" not in db for side in ("plus","minus")):
                # The live controller can advance after the JSONL snapshot.
                # Verify only the collected prefix. Full mode requires every row.
                print(f"{g}: collected {len(pairs)}/{len(updates)} pairs, later history unchecked")
                break
            for side in ("plus","minus"):
                key=f"{g}{t:02}_{side}"
                endpoint(db[key],g,u,side)
                checked.add(key)
                scores.append(db[key]["Q"])
            if u["reason"]!="geometry_rejected":
                if None in scores:must(u["after"]==u["z"] and u["reason"]=="invalid_pair","bad invalid pair")
                else:
                    grad=(scores[0]-scores[1])*np.array(u["delta"])/(2*u["c"]*rules["scale"])
                    must(np.allclose(grad,u["gradient"],rtol=1e-12,atol=1e-14),"gradient")
                    if u["reason"]=="updated":
                        predicted=np.array(u["z"]);a=u["active"]
                        predicted[a]+=grad[a]*u["eta"]*u["step_scale"]
                        must(np.allclose(predicted,u["after"],atol=1e-14,rtol=0),"step")
            pairs.append(tuple(scores))
        state=replay(pairs,rules["scale"],rules["threshold"],feasible,g,plan["seed"],rounds=plan["rounds"])
        if partial and len(pairs)<len(updates):
            must(state["updates"]==updates[:len(pairs)],"prefix replay "+g)
            expect(dict(id=g,**updates[len(pairs)]),**state["next"])
        else:
            must(state==hist[g],"controller replay "+g)
        if partial and state["next"]:
            # One side or both sides of the next round can be in the ledger
            # while the interleaved controller is waiting on another group.
            u=state["next"]
            for side in ("plus","minus"):
                key=f"{g}{u['t']:02}_{side}"
                if key in db:
                    endpoint(db[key],g,u,side)
                    checked.add(key)
        if not partial:
            must(len(pairs)==plan["rounds"] and state["center"]==reviewed[g],"wrong center")
    must(checked=={r["id"] for r in rows if r["phase"]=="train"},"unexpected training row")
    counts=collections.Counter(r["phase"] for r in rows)
    if not partial:
        review_inputs(db,reviewed,plan,streams)
        for r in rows:
            if r["phase"]=="extra":
                g=r["group"];name=g+"_quarter"
                expect(r,side="extra",env_id="nominal",seed=plan["seed"],batch=name,
                       **case(name,reviewed[g],NOM,sub=8))
        for phase,key in [("train","training_slots"),("review","review_slots"),("audit","final_audit_slots")]:
            must(counts[phase]==plan[key],"quota "+phase)
        traces=collections.defaultdict(list)
        with gzip.open(out/"traces.csv.gz","rt",encoding="ascii") as f:
            keys=("t_s","com_x_mm","normal_rear_N","normal_front_N","arch_mm")
            for r in csv.DictReader(f):traces[r["id"]].append([float(r[k]) for k in keys])
        for name,r in db.items():
            if r["S"] is not None:trace(r,traces[name])
    if local:
        for row in rows:
            if "raw" in row:must(digest(root/row["raw"])==row["raw_sha256"],"raw "+row["id"])
            if "source_sha256" in row:
                d=root/"local"/row["batch"]
                must(digest(d/"Crawl.java")==row["source_sha256"],"Java "+row["id"])
                original=next(c for c in load(d/"input.json") if c["id"]==row["id"])
                expect(row,**original)
        with (out/"models.csv").open() as f:
            for r in csv.DictReader(f):must(digest(root/r["path"])==r["sha256"],r["path"])
    print("PASS",dict(counts),"local" if local else "portable","partial" if partial else "complete")

if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--folder",type=Path,default=HERE)
    parser.add_argument("--local",action="store_true")
    parser.add_argument("--partial",action="store_true",help="check the available training prefix only")
    args=parser.parse_args()
    verify(args.folder.resolve(),local=args.local,partial=args.partial)
