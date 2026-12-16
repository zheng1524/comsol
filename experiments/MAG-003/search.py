"""Paired robust optimization. Each worker owns a single strategy and cache."""
import os
for key in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS"):
    os.environ[key] = "1"
import copy
from concurrent.futures import ProcessPoolExecutor
from hashlib import sha256
import json
import time
import cma
import numpy as np
from fields import BANK, decode, fixed
from solid import simulate, VIEWS, ROOT
from diagnose import DATA

SEEDS = (41,73,109)
GROUPS = ("C","D","P","F","K","E")
BUDGET = 64
START = json.loads((DATA/"panel.jsonl").read_text().splitlines()[19])
SPEC = sha256(b"".join((ROOT/p).read_bytes().replace(b"\r\n",b"\n") for p in
    ["config.json","solid.py","fields.py","search.py","FROZEN.md"])).hexdigest()

def descriptor(runs):
    return (int(np.mean([r["arch_mm"] for r in runs])/.5),
            int(np.mean([r["front_swing"] for r in runs])/.1))

def quality(r):
    return r["score"] if r["score"] is not None else -1.e6

class Trial:
    def __init__(self, group, seed):
        self.group,self.seed = group,seed
        self.path = DATA/"search"/f"{group}{seed}.jsonl"
        self.saved = list(map(json.loads,self.path.read_text().splitlines())) if self.path.exists() else []
        if any(r["spec"]!=SPEC for r in self.saved):
            raise ValueError("Frozen inputs changed. Use a separate output folder.")
        self.cache = {}
        self.best = None
        self.n = 0
        self.clock = time.perf_counter()-(self.saved[-1]["elapsed_s"] if self.saved else 0.)

    def __call__(self,d,op,parent=0,stage=0):
        self.n += 1
        a,rec = decode(d)
        key = rec["design_sha"]
        if self.n<=len(self.saved):
            r = self.saved[self.n-1]
            if (key!=r["design_sha"] or r["genome"]!=d or r["op"]!=op or r["parent"]!=parent):
                raise RuntimeError("Non-deterministic replay")
        else:
            hit = key in self.cache
            runs = []
            if rec["geometry"]=="ok":
                runs = self.cache[key] if hit else [simulate(a,e) for e in VIEWS]
            good = bool(runs) and all(s["status"]=="ok" for s in runs)
            score = min(s["mean_mm"] for s in runs) if good else None
            r = dict(**rec,spec=SPEC,group=self.group,seed=self.seed,n=self.n,stage=stage,
                op=op,parent=parent,runs=runs,hit=hit,forwards=0 if hit else len(runs),
                steps=0 if hit else sum(s["steps"] for s in runs),score=score,
                bin=descriptor(runs) if good else None,elapsed_s=time.perf_counter()-self.clock)
            with self.path.open("a",encoding="utf8") as handle:
                print(json.dumps(r,allow_nan=False,separators=(",",":")),file=handle)
        if r["runs"]:
            self.cache[key] = r["runs"]
        if r["score"] is not None and (self.best is None or quality(r)>quality(self.best)):
            self.best = r
        return r

def continuous(trial):
    winner = np.array(START["genome"]["p"])
    for stage,(dim,count) in enumerate(zip((10,18,26),(16,16,32))):
        dim = {"C":10,"D":26}.get(trial.group,dim)
        active = [k for k in range(dim) if trial.group!="F" or k not in range(6,10)]
        anchor = np.pad(winner,(0,dim-len(winner)))
        source = trial.best["n"] if trial.best else 0
        es = cma.CMAEvolutionStrategy(anchor[active],.23,dict(bounds=[-1,1],popsize=8,
                 seed=trial.seed+stage*10000,verbose=-9))
        for g in range(count//8):
            batch = es.ask()
            if g==0:
                batch[0] = anchor[active].copy()
            losses = []
            for i,z in enumerate(batch):
                p = anchor.copy()
                p[active] = z
                r = trial(fixed(p),"anchor" if i==g==0 else "cma",source,stage)
                if r is trial.best:
                    winner = p
                losses.append(-quality(r))
            es.tell(batch,losses)

def mutate(d,random,evolve):
    d = copy.deepcopy(d)
    p,bank = d["p"],d["basis"]
    u = random.random()
    if u<.30:
        ids = random.choice(6,size=random.integers(1,5),replace=False)
        for j in ids:
            p[j] = float(np.clip(p[j]+random.normal(0.,.19),-1,1))
        return d,"polynomial"
    if u<.50:
        k = random.integers(6,10)
        p[k] = float(np.clip(p[k]+random.choice([-1,1])/(3 if k%2==0 else 1),-1,1))
        return d,"layout"
    weights = random.normal(0.,.38,size=2).clip(-1,1).tolist()
    if evolve and (not bank or (u<.71 and len(bank)<8)):
        bank.append([random.uniform(0,24),random.uniform(0,8),
                     random.uniform(1.5,6),random.uniform(1,3.5),*weights])
        return d,"birth"
    i = int(random.integers(len(bank)))
    if evolve and .71<=u<.78:
        del bank[i]
        return d,"delete"
    if evolve and .78<=u<.9:
        bank[i][:4] = np.clip(random.normal(bank[i][:4],[2.,1.,.8,.6]),
                                [0,0,1.5,1.],[24,8,6,3.5]).tolist()
        return d,"move_resize"
    bank[i][4:] = np.clip(np.add(bank[i][4:],weights),-1,1).tolist()
    return d,"weight"

def illuminate(trial):
    rng = np.random.default_rng(trial.seed)
    evolving = trial.group=="E"
    d = copy.deepcopy(START["genome"])
    if not evolving:
        d["basis"] = copy.deepcopy(BANK)
    archive = {}
    source = 0
    op = "anchor"
    for i in range(BUDGET):
        if i:
            elites = list(archive.values())
            par = trial.best if rng.random()<.5 else elites[rng.integers(len(elites))]
            source = par["n"]
            d,op = mutate(par["genome"],rng,evolving)
        r = trial(d,op,source)
        if r["score"] is None:
            continue
        label = tuple(r["bin"])
        if label not in archive or quality(r)>=quality(archive[label]):
            archive[label] = r

def worker(group,seed):
    t = Trial(group,seed)
    (illuminate if group in ("K","E") else continuous)(t)
    assert t.n==BUDGET
    print(seed,group,t.n,t.best["score"],t.best["design_sha"][:10],flush=True)

def main():
    assert START["design_sha"].startswith("ddbeb4a5cfe8")
    (DATA/"search").mkdir(exist_ok=True)
    begin = time.time()
    with ProcessPoolExecutor(6) as pool:
        for seed in SEEDS:
            futures = [pool.submit(worker,group,seed) for group in GROUPS]
            for job in futures:
                job.result(timeout=1800)
            print("done",seed,round(time.time()-begin,2),flush=True)
    print(SPEC)

if __name__=="__main__":
    main()
