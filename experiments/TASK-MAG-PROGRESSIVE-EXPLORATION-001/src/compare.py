"""Sequential constrained BO, deterministic next-point proposals, per-evaluation restart."""
import os
for variable in ("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS"):
    os.environ[variable]="1"

import argparse
import hashlib
import json
import sys
from pathlib import Path
from time import perf_counter
import numpy as np
from scipy.special import ndtr, log_ndtr
from scipy.stats import qmc
from sklearn.gaussian_process import GaussianProcessRegressor
from sklearn.gaussian_process.kernels import Matern
from beam import ROOT, CONFIG, evaluate, digest, pad

STRATEGIES=["fixed2","direct8","progressive","sobol8"]
SOURCE=hashlib.sha256(Path(__file__).read_bytes()+(ROOT/"src/beam.py").read_bytes()).hexdigest()[:16]


def sobol(dim, seed, power):
    return 2*qmc.Sobol(dim,scramble=True,seed=seed).random_base2(power)-1


def select(history, strategy, seed, budget, quotas, pool_power):
    i=len(history)
    dim=8
    stage_start=0
    if strategy=="fixed2":
        dim=2
    elif strategy=="progressive":
        if i<quotas[0]:
            dim=2
        elif i<sum(quotas[:2]):
            dim,stage_start=4,quotas[0]
        else:
            dim,stage_start=8,sum(quotas[:2])
    if i==0:
        return np.zeros(dim),dim,"baseline",1,0
    if strategy=="sobol8" or i<5:
        point=sobol(dim,seed,int(np.ceil(np.log2(budget))))[i-1]
        return point,dim,"Sobol",1,0
    if stage_start and i-stage_start<4:
        # Free nonzero coordinates even if the incumbent sits on a saturated parent.
        point=sobol(dim,seed+dim,2)[i-stage_start]
        return point,dim,"release_probe",1,0
    rng=np.random.default_rng(np.random.SeedSequence([seed,i,dim]))
    pool=sobol(dim,int(rng.integers(2**30)),pool_power)
    records=[r for r in history if r["J"] is not None]
    if not records:
        return pool[0],dim,"recovery_sampling",len(pool),0
    X=np.array([r["x"][:dim] for r in records])
    Y=np.array([[r["J"],*r["constraints"]] for r in records])
    feasible=(Y[:,1:]<=0).all(axis=1)
    if feasible.any():
        best_idx=np.flatnonzero(feasible)[np.argmax(Y[feasible,0])]
    else:
        best_idx=np.argmin(np.maximum(Y[:,1:],0).sum(axis=1))
    # Half the pool is global. Local trials reflect at the cube faces.
    perturb=sobol(dim,int(rng.integers(2**30)),pool_power)
    scales=np.resize([.06,.2,.55],len(perturb))
    raw=X[best_idx]+perturb*scales[:,None]
    local=1-np.abs((raw+1)%4-2)
    pool=np.vstack([pool,local])
    valid=np.ones(len(pool),dtype=bool)
    for previous in X:
        valid &= np.any(abs(pool-previous)>1e-10,axis=1)
    if not valid.any():
        raise RuntimeError("bounded candidate pool exhausted")
    n_proposed=len(pool)
    pool=pool[valid]
    # Independent output GPs with shared fixed covariance; sklearn factors K once.
    gp=GaussianProcessRegressor(Matern(length_scale=.7,nu=2.5),alpha=1e-8,
                                optimizer=None,normalize_y=True)
    gp.fit((X+1)/2,Y)
    mu,sigma=gp.predict((pool+1)/2,return_std=True)
    sigma=np.maximum(sigma,1e-12)
    score=log_ndtr(-mu[:,1:]/sigma[:,1:]).sum(axis=1)
    mode="feasibility"
    if feasible.any():
        improvement=mu[:,0]-Y[best_idx,0]
        z=improvement/sigma[:,0]
        ei=improvement*ndtr(z)+sigma[:,0]*np.exp(-z*z/2)/np.sqrt(2*np.pi)
        score+=np.log(np.maximum(ei,1e-300))
        mode="constrained_EI"
    return pool[np.argmax(score)],dim,mode,n_proposed,int((~valid).sum())


def run_one(folder,strategy,seed,plan,c):
    budget=sum(plan["quotas"])
    run_id=f"{strategy}-{seed}"
    log=folder/(run_id+".jsonl")
    # JSONL is the checkpoint. Discard an incomplete final line after interruption.
    history=[]
    if log.exists():
        raw=log.read_bytes()
        end=raw.rfind(b"\n")+1
        if end<len(raw):
            with log.open("r+b") as f:
                f.truncate(end)
        history=[json.loads(line) for line in raw[:end].splitlines()]
    fingerprint=digest([SOURCE,plan,c])
    if any(r["fingerprint"]!=fingerprint or r["i"]!=i+1 for i,r in enumerate(history)):
        raise ValueError("checkpoint incompatible with source, plan or config")
    prior=history[-1]["wall_s"] if history else 0.
    run_start=perf_counter()
    for i in range(len(history),budget):
        start=perf_counter()
        point,dim,kind,proposed,rejected=select(history,strategy,seed,budget,plan["quotas"],plan["pool_power"])
        opt=perf_counter()-start
        x=pad(point)
        r=evaluate(x,c)
        r.update(run_id=run_id,seed=seed,strategy=strategy,stage=dim,i=i+1,x=x.tolist(),
                 config_id=digest(c),model=c["version"],code=SOURCE,fingerprint=fingerprint,
                 optimizer_s=opt,wall_s=prior+perf_counter()-run_start,proposal=kind,
                 pool_candidates=proposed,duplicate_rejections=rejected,geometry_rejections=0,
                 physics_evaluations=1 if r["status"]!="geometry" else 0,internal_solves=len(r["loads"]),retries=0)
        with log.open("a",encoding="utf8") as f:
            f.write(json.dumps(r,allow_nan=False,separators=(",",":"))+"\n")
        history.append(r)
    return history


def main():
    p=argparse.ArgumentParser()
    p.add_argument("--plan",default="configs/main.json")
    p.add_argument("--out",default="results/main")
    args=p.parse_args()
    plan=json.loads(Path(args.plan).read_text())
    c=dict(CONFIG,**plan.get("overrides",{}))
    folder=Path(args.out)
    folder.mkdir(parents=True,exist_ok=True)
    manifest=dict(plan=plan,config=c,source=SOURCE,python=sys.version)
    manifest_path=folder/"manifest.json"
    if manifest_path.exists() and json.loads(manifest_path.read_text())!=manifest:
        raise ValueError("different run manifest; use a fresh output folder")
    manifest_path.write_text(json.dumps(manifest,indent=2))
    for i,seed in enumerate(plan["seeds"]):
        # Rotate order to spread cold start and background machine effects.
        for strategy in STRATEGIES[i%4:]+STRATEGIES[:i%4]:
            rows=run_one(folder,strategy,seed,plan,c)
            ok=[r["J"] for r in rows if r["feasible"]]
            print(strategy,seed,len(rows),max(ok,default=None),round(rows[-1]["wall_s"],3),flush=True)

if __name__=="__main__":
    main()
