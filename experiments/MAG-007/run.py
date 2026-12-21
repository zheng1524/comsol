"""One common birth, two independent searches, then locked evaluations."""
from concurrent.futures import ThreadPoolExecutor
import argparse, time
import numpy as np
from geometry import C, OUT, read, save, birth, decode, baseline, swap_test
from evaluate import preflight, evaluate

def batch(items):
    t = time.perf_counter()
    with ThreadPoolExecutor(max_workers=4) as pool:
        result = list(pool.map(lambda q: evaluate(*q),items))
    return {r["tag"]:r for r in result},time.perf_counter()-t

def start():
    z,g,info = birth()
    if (OUT/"initial.json").exists():
        return
    info.update(z=z,geometry=g,H0=baseline(),swap=swap_test(z),rest_error_mm=preflight())
    save(OUT/"preflight.json",info)
    _,sec = batch([(key+"_"+env,env,val) for key,val in [("H0",None),("U0",z)] for env in C["mu"]])
    save(OUT/"initial.json",dict(batch_s=sec))

def search(n):
    from search import plan,finish
    for k in range(1,n+1):
        if (OUT/"timing"/f"round{k:02}.json").exists():
            continue
        jobs,plans = plan(k)
        scores,sec = batch(jobs)
        finish(k,jobs,plans,scores,sec)

def phase(name,jobs):
    stamp = OUT/"timing"/(name+".json")
    res,sec = batch(jobs)
    if not stamp.exists():
        save(stamp,dict(batch_s=sec))
    return res

def validate():
    from tracks import pack
    last = {e:read(OUT/"rounds"/f"{e}12.json") for e in C["mu"]}
    end = phase("final_centers",[(e+"12c",e,p["after"]) for e,p in last.items()])
    designs = {}
    for e,p in last.items():
        elite = read(OUT/"runs"/(p["winner"]+".json"))
        designs[e] = max((a for a in (elite,end[e+"12c"]) if not a["status"]),key=lambda a:a["S"])
    # Lock both names and physical parameters before allowing cross-surface calls.
    frozen = {e:dict(tag=r["tag"],z=r["z"],S=r["S"]) for e,r in designs.items()}
    lockfile = OUT/"locked.json"
    if lockfile.exists():
        assert frozen==read(lockfile)
    else:
        save(lockfile,frozen)
    print("locked",[(x,q["tag"],q["S"]) for x,q in frozen.items()],flush=True)
    phase("cross",[(e+"best_"+u,u,p["z"]) for e,p in frozen.items() for u in C["mu"] if u!=e])
    for mode in ["half","fine"]:
        phase(mode,[(e+"best_"+u+"_"+mode,u,p["z"],mode) for e,p in frozen.items() for u in C["mu"]])
    for p in (OUT/"runs").glob("*.json"):
        pack(p.stem)

if __name__=="__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--through",type=int,default=12,choices=range(13))
    parser.add_argument("--validate",action="store_true")
    args = parser.parse_args()
    start()
    search(args.through)
    if args.validate:
        assert args.through==12
        validate()
