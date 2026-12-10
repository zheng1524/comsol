"""Cross-test each distinct group winner and audit the highest scoring design per surface."""
import argparse
from concurrent.futures import ProcessPoolExecutor
import json
from pathlib import Path
import numpy as np
from design import SEED,decode,digest
from evaluate import evaluate


def best_rows(search):
    winners={}
    for path in sorted(search.glob("*.jsonl")):
        rows=[json.loads(s) for s in path.read_text().splitlines()]
        good=[r for r in rows if r["status"]=="ok"]
        if good:
            winners[path.stem]=max(good,key=lambda r:r["mean_mm"])
    return winners


def execute(job):
    name,path,params,env,opts=job
    path=Path(path)
    target=path/(name+".json")
    if not target.exists():
        r=evaluate(params,env=env,drive=0.25,viscosity=0.8,save=path/(name+".npz"),**opts)
        r.update(case=name,strategy="independent_review",seed=None,retries=0,cache_hit=False)
        temp=target.with_suffix(".tmp")
        temp.write_text(json.dumps(r,indent=1,allow_nan=False),encoding="utf8")
        temp.replace(target)
    return name


def main():
    p=argparse.ArgumentParser()
    p.add_argument("search",type=Path)
    p.add_argument("output",type=Path)
    p.add_argument("--workers",type=int,default=2)
    args=p.parse_args()
    winners=best_rows(args.search)
    args.output.mkdir(exist_ok=True,parents=True)
    base=dict(params=SEED.tolist(),design_sha=digest(decode(SEED)[0]),env="ref")
    distinct=[r for pth in args.search.glob("ref-*.jsonl") for line in pth.read_text().splitlines()
              if (r:=json.loads(line))["status"]=="ok" and r["design_sha"]!=base["design_sha"]]
    if distinct:
        winners["ref_distinct"]=max(distinct,key=lambda r:r["mean_mm"])
    jobs={}
    def submit(r,env,tag,**opts):
        name=r["design_sha"][:16]+"-"+env+"-"+tag
        jobs[name]=(name,str(args.output),r["params"],env,{"refine":3,**opts})
        return name
    manifest={}
    for key,r in {"baseline":base,**winners}.items():
        manifest[key]={env:submit(r,env,"primary") for env in ("ref","low")}
        if key.startswith("low-"):
            manifest[key]["low_mesh"]=submit(r,"low","mesh",refine=4)
    for env in ("ref","low"):
        group=[r for r in winners.values() if r["env"]==env]
        if group:
            r=max(group,key=lambda v:v["mean_mm"])
            manifest["audit_"+env]={"timestep":submit(r,env,"dt",dt_scale=0.5),
              "long":submit(r,env,"long",warm=4,cycles=8),"space":submit(r,env,"mesh",refine=4)}
    if "ref_distinct" in winners:
        r=winners["ref_distinct"]
        manifest["audit_distinct"]={"timestep":submit(r,"ref","dt",dt_scale=0.5),
              "long":submit(r,"ref","long",warm=4,cycles=8),"space":submit(r,"ref","mesh",refine=4)}
    (args.output/"manifest.json").write_text(json.dumps(manifest,indent=2),encoding="utf8")
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        for name in pool.map(execute,jobs.values()):
            print(name,flush=True)


if __name__=="__main__":
    main()
