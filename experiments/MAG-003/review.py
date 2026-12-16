"""Blind post-search reranking on the exact same undeformed labels."""
from concurrent.futures import ThreadPoolExecutor,as_completed
from pathlib import Path
import argparse
import csv
import json
import time
import numpy as np
from search import GROUPS,SEEDS,START,SPEC,BUDGET
from solid import ROOT,VIEWS,simulate
from diagnose import DATA
from fields import decode

REVIEW = DATA/"review"
TRACK = DATA/"tracks"
def dump(p,d):
    p.write_text(json.dumps(d,indent=2,ensure_ascii=False,allow_nan=False)+"\n",encoding="utf8")

def csvout(p,rows):
    with p.open("w",newline="",encoding="utf8") as f:
        writer = csv.DictWriter(f,fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)

def runs():
    for s in SEEDS:
        for g in GROUPS:
            records = list(map(json.loads,(DATA/"search"/f"{g}{s}.jsonl").read_text().splitlines()))
            assert len(records)==BUDGET
            for n,r in enumerate(records):
                assert r["spec"]==SPEC and r["n"]==n+1
                assert decode(r["genome"])[1]["design_sha"]==r["design_sha"]
            yield g,s,records

def idof(r):
    return r["design_sha"][:12]

def screen():
    entries,summaries,champions = {},[],{}
    for g,s,records in runs():
        valid = [r for r in records if r["score"] is not None]
        top = max(valid,key=lambda r:r["score"])
        champions.setdefault(idof(top),top)
        first = next((r for r in valid if r["score"]>=.30),{})
        for r in valid:
            entries.setdefault(idof(r),r)
        summaries.append(dict(group=g,seed=s,n=len(records),geom=sum(r["geometry"]=="ok" for r in records),
            valid=len(valid),unique=len({idof(r) for r in valid}),forwards=sum(r["forwards"] for r in records),
            hits=sum(r["hit"] for r in records),wall_s=records[-1]["elapsed_s"],
            first_n=first.get("n"),first_s=first.get("elapsed_s"),best_n=top["n"],digest=idof(top),
            score=top["score"],ref=top["runs"][0]["mean_mm"],low=top["runs"][1]["mean_mm"]))
    for r in sorted(entries.values(),key=lambda r:-r["score"]):
        if len(champions)>=18:
            break
        champions.setdefault(idof(r),r)
    champions.setdefault(idof(START),entries[idof(START)])
    csvout(DATA/"groups.csv",summaries)
    dump(DATA/"shortlist.json",champions)
    return champions

def simulate_set(records,tests,output,threads=6):
    begin = time.perf_counter()
    path = REVIEW/output
    done = []
    if path.exists():
        done = list(map(json.loads,path.read_text().splitlines()))
    completed = {(r["digest"],r["test"],r["env"]) for r in done}
    with ThreadPoolExecutor(threads) as pool,path.open("a",encoding="utf8") as stream:
        todo = {}
        for test,overrides in tests.items():
            for key,r in records.items():
                for e in VIEWS:
                    if "mu" in overrides and e=="low":
                        continue
                    if (key,test,e) in completed:
                        continue
                    settings = overrides.copy()
                    if settings.pop("track",False):
                        settings["save"] = TRACK/f"{key}-{e}-{test}.npz"
                    future = pool.submit(simulate,np.array(r["labels"]),e,**settings)
                    todo[future] = (key,test,e)
        for job in as_completed(todo):
            key,test,e = todo[job]
            result = dict(digest=key,test=test,**job.result())
            done.append(result)
            print(json.dumps(result,allow_nan=False),file=stream,flush=True)
            print(key,test,e,result["status"],round(result.get("mean_mm",0.),4),
                  round(time.perf_counter()-begin,1),flush=True)
    return done

def qualifies(r):
    return r["status"]=="ok" and min(r["step_mm"])>0

def rank(records,extras):
    results = []
    for key,v in records.items():
        rows = v["runs"]+[r for r in extras if r["digest"]==key]
        valid = all(qualifies(r) for r in rows)
        floor = min(r.get("mean_mm",-1e6) for r in rows)
        summary = dict(digest=key,source=f'{v["group"]}{v["seed"]}.{v["n"]}',valid=valid,floor_mm=floor)
        for r in sorted(rows,key=lambda r:(r.get("test",""),r["env"])):
            summary[r.get("test","screen")+"_"+r["env"]] = r.get("mean_mm")
        results.append(summary)
    return sorted(results,key=lambda r:(not r["valid"],-r["floor_mm"]))

def main(extra=True):
    REVIEW.mkdir(exist_ok=True)
    TRACK.mkdir(exist_ok=True)
    records = screen()
    mesh = simulate_set(records,{"mesh":dict(div=2)},"mesh.jsonl")
    order = rank(records,mesh)
    csvout(REVIEW/"mesh.csv",order)
    keep = [r["digest"] for r in order if r["valid"]][:6]
    candidates = {key:records[key] for key in keep}
    candidates.setdefault(idof(START),records[idof(START)])
    full = simulate_set(candidates,dict(fine=dict(div=3,track=True),long=dict(div=2,cycles=10),
                       R=dict(div=2,rotate=True),half=dict(div=2,scale=.5)),"full.jsonl")
    ranking = rank(candidates,mesh+full)
    csvout(REVIEW/"ranking.csv",ranking)
    first = next((r for r in ranking if r["valid"] and r["digest"] in keep),ranking[0])
    best = candidates[first["digest"]]
    print("picked",first,flush=True)
    dump(DATA/"selected.json",dict(**best,selection=first))
    if extra:
        tests = dict(finer=dict(div=4),middle=dict(div=2,mu=.365),off=dict(div=2,amp=0.),
                     free=dict(div=2,mu=0.),heavy=dict(div=2,heavy=1.5),stiff=dict(div=2,stiff=2.,scale=.6))
        simulate_set({idof(START):records[idof(START)],idof(best):best},tests,"audit.jsonl")
if __name__=="__main__":
    main()
