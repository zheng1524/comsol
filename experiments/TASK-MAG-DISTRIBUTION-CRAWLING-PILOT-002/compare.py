"""Evaluate the preflight gate, then run a matched-restart, paired CMA-ES pilot."""
import argparse
import json
import time
from pathlib import Path

import cma
import numpy as np
from design import SEED
from evaluate import evaluate

SUITES={
    "elastic":("weak_fine","fine_dt","finer","fine_long"),
    "viscous":("visc","visc_dt","visc_finer","visc_long"),
    "viscous_third":("visc_finer","third_dt","quarter","third_long"),
}


def gate(folder,names):
    cases=[json.loads((folder/(name+".json")).read_text()) for name in names]
    base=cases[0]
    tolerance=max(0.05,0.20*abs(base.get("mean_mm",0.)))
    checks={}
    for r in cases:
        checks[r["case"]]=bool(r["status"]=="ok" and min(r.get("step_mm",[0]))>0 and
                                 r.get("mean_mm",0)>0.05 and abs(r["mean_mm"]-base["mean_mm"])<=tolerance)
    return checks,base,tolerance


def run(folder,group,env,seed,base,quotas):
    path=folder/f"{env}-{group}-{seed}.jsonl"
    rows=[json.loads(line) for line in path.read_text().splitlines()] if path.exists() else []
    batch_start=time.perf_counter()
    previous_s=rows[-1]["elapsed_s"] if rows else 0.
    cursor=0
    best=None
    for stage,(dim,budget) in enumerate(zip((10,18,34),quotas)):
        dim=10 if group=="C" else 34 if group=="D" else dim
        active=[i for i in range(dim) if group!="F" or not 6<=i<10]
        inherited=np.pad(SEED,(0,dim-10)) if best is None else np.pad(best["params"],(0,dim-len(best["params"])))
        es=cma.CMAEvolutionStrategy(inherited[active],0.28,{"seed":seed+stage*10000,
                    "popsize":4,"bounds":[-1.,1.],"verbose":-9})
        for gen in range(budget//4):
            points=es.ask()
            if gen==0:
                points[0]=inherited[active].copy()
            losses=[]
            for proposal in points:
                p=inherited.copy()
                p[active]=proposal
                if cursor<len(rows):
                    r=rows[cursor]
                    if not np.allclose(r["params"],p,atol=1e-12,rtol=0):
                        raise RuntimeError("saved sequence differs on replay")
                else:
                    r=evaluate(p,env,refine=base["refine"],drive=base["drive"],
                               viscosity=base.get("viscosity_Pa_s",0.),period=base.get("period_s",0.12))
                    r.update(strategy=group,seed=seed,stage=stage,submission=cursor+1,
                             mode="formal",retries=0,cache_hit=False)
                    r["elapsed_s"]=time.perf_counter()-batch_start+previous_s
                    with path.open("a",encoding="utf8") as f:
                        f.write(json.dumps(r,allow_nan=False)+"\n")
                if r["status"]=="ok":
                    losses.append(-r["mean_mm"])
                    if best is None or r["mean_mm"]>best["mean_mm"]:
                        best=r
                else:
                    losses.append(1e6)
                cursor+=1
            es.tell(points,losses)
    return best


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument("preflight",type=Path)
    parser.add_argument("output",type=Path)
    parser.add_argument("--run",action="store_true")
    parser.add_argument("--suite",choices=SUITES,default="elastic")
    parser.add_argument("--seed",default=23,type=int)
    parser.add_argument("--group",choices=["C","D","P","F"])
    parser.add_argument("--env",choices=["ref","low"],default="ref")
    parser.add_argument("--quotas",type=int,nargs=3,default=[16,16,28])
    args=parser.parse_args()
    checks,base,tol=gate(args.preflight,SUITES[args.suite])
    print(json.dumps(dict(suite=args.suite,checks=checks,tolerance_mm=tol,ready=all(checks.values()))))
    if not args.run or not all(checks.values()):
        return
    args.output.mkdir(parents=True,exist_ok=True)
    if any(n<4 or n%4 for n in args.quotas):
        parser.error("each quota must contain complete four-member generations")
    for group in ([args.group] if args.group else ["C","D","P","F"]):
        run(args.output,group,args.env,args.seed,base,args.quotas)


if __name__=="__main__":
    main()

