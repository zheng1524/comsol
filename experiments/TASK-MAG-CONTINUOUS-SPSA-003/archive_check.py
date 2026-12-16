"""Read-only replay of the completed controller. No solver calls or history writes."""
from pathlib import Path
import json,csv,datetime as dt
import pilot,batch,solve
from native import parts
from solve import HERE,digest
from pilot import must,load

def check():
    out=HERE/"results";root=HERE/"local"
    ledger=[json.loads(s) for s in (out/"evaluations.jsonl").read_text("utf8").splitlines()]
    plan=load(HERE/"protocol.json")
    lock=load(out/"lock.json")
    must(lock["files"]==pilot.fingerprint(),"source fingerprint")
    for r in ledger:
        if r.get("log_sha256"):must(digest(HERE/r["log"])==r["log_sha256"],"log "+r["id"])
    reviewed=[r for r in ledger if r["phase"]=="review"]
    trained=[r for r in ledger if r["phase"]=="train"]
    seen={tuple(r["xi"]) for r in ledger if r["phase"] in ("train","preflight")}
    for r in reviewed:
        if r["env_id"]!="nominal":must(tuple(r["xi"]) not in seen,"condition leak")
    def blocked(*a,**kw):raise RuntimeError("missing result, would launch job")
    latest={}
    def snapshot(path,data):latest[path.name]=data
    opts=dict(root=root,out=out,resume=True)
    originals=batch.execute,solve.execute,pilot.save,batch.ingest
    try:
        batch.execute=solve.execute=batch.ingest=blocked
        pilot.save=snapshot
        for n in (1,plan["rounds"]):
            pilot.formal(HERE,opts,n,"full")
            for g,h in load(out/"history.json").items():
                must(latest["history.json"][g]["updates"]==h["updates"][:n],"controller replay "+g)
        for key in ("centers.json","history.json"):must(latest[key]==load(out/key),"changed "+key)
    finally:
        batch.execute,solve.execute,pilot.save,batch.ingest=originals
    reopened={}
    for name,b in [("verifyZero","baseline"),("verifyA","A_nominal"),("verifyN","N_nominal")]:
        if not (root/name/"native.json").exists():continue
        old=root/b/"case_Robot.mph";new=root/name/"readback.mph"
        info=load(root/name/"native.json")
        must(info["same"] and digest(old)==info["sha256"] and parts(old)==parts(new)==info["parts"],"reopen "+name)
        reopened[b]=dict(solution_blocks=len(info["parts"]),reopen_s=info["reopen_s"],sha256=info["sha256"])
    def timestamp(p):return dt.datetime.fromtimestamp(p.stat().st_mtime).isoformat(timespec="microseconds")
    stamp=dict(last_training_receipt=max(timestamp(root/r["batch"]/"receipts.json") for r in trained if r["status"]!="geometry_rejected"),
               centers_written=timestamp(out/"centers.json"),
               first_review_input=min(timestamp(root/r["batch"]/"input.json") for r in reviewed))
    info=dict(chronology_local=stamp,stamp_order=list(stamp.values())==sorted(stamp.values()),
              centers_semantic_replay=True,resumed_through=[1,plan["rounds"]],reopened=reopened,
              formal_reviews=len(reviewed),non_nominal_review_inputs_in_train_or_pilot=0,
              design_hashes={r["group"]:r["design_sha256"] for r in reviewed if r["env_id"]=="nominal"})
    for r in reviewed:must(info["design_hashes"][r["group"]]==r["design_sha256"],"changed center design")
    extra=HERE/"rerun_one"/"local"/"zero"
    if (extra/"timing.json").exists():
        r=load(extra/"records.json")[0]
        a=HERE/"rerun_one"/"results"/"raw"/"zero.npz"
        must(digest(a)==r["raw_sha256"],"reconstruction")
        info["single_case_test"]=dict(S=r["S"],wall_s=load(extra/"timing.json")["wall_s"],
                  raw_sha256=r["raw_sha256"],mph_sha256=digest(extra/"case_Robot.mph"))
    return info

if __name__=="__main__":
    import sys
    info=check()
    print(json.dumps(info,indent=2))
    if "--write" in sys.argv:
        (HERE/"results"/"provenance.json").write_text(json.dumps(info,indent=2)+"\n",encoding="utf8",newline="\n")
