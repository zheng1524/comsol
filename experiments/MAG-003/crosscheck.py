"""Post-selection outside-model audit. Inject only the reference design, never a target motion."""
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from types import FunctionType
import sys
import json
import numpy as np
from solid import ROOT, VIEWS, C
from review import DATA, REVIEW, START, idof

PRIOR = ROOT.parent/"TASK-MAG-DISTRIBUTION-CRAWLING-PILOT-002"

def run(record,env):
    sys.path.insert(0,str(PRIOR))
    import evaluate as legacy
    assert Path(legacy.__file__).resolve().parent==PRIOR
    for k in ("rho","young_Pa","poisson","remanent_M_A_m","period_s","friction","depth_m","cell_m"):
        assert legacy.CFG[k]==C[k]
    def supply(p):
        return np.array(record["labels"],np.uint8),np.array(record["module_origins"]),"ok"
    f = legacy.evaluate
    forward = FunctionType(f.__code__,dict(f.__globals__,decode=supply),f.__name__,f.__defaults__,f.__closure__)
    r = forward([],env=env,refine=3,drive=C["B_T"]/legacy.CFG["B_T"],
                viscosity=C["viscosity_Pa_s"],warm=C["warm_periods"])
    assert r["design_sha"]==record["design_sha"]
    r["digest"] = idof(record)
    return r

def main():
    best = json.loads((DATA/"selected.json").read_text())
    with ProcessPoolExecutor(4) as pool:
        futures = [pool.submit(run,r,e) for r in (START,best) for e in VIEWS]
        with (REVIEW/"mpm.jsonl").open("w") as f:
            for job in futures:
                r = job.result(timeout=600)
                print(r["digest"],r["env"],r["status"],r.get("mean_mm"),flush=True)
                print(json.dumps(r,allow_nan=False),file=f,flush=True)
if __name__=="__main__":
    main()
