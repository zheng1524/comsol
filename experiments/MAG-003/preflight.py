"""Choose a stable positive control from a fixed panel, independent of formal submissions."""
import json
from concurrent.futures import ThreadPoolExecutor
import itertools
import numpy as np
from fields import fixed,decode
from solid import simulate, VIEWS, ROOT

def pair(q):
    a,r = decode(fixed(q))
    if r["geometry"]=="ok":
        r["runs"] = [simulate(a,e) for e in VIEWS]
    return r

def panel():
    for c,t,z in [(0,0,0),(.25,-.1,-.8),(.30,0,0),(.36,-.15,0),(.23,-.23,0),(.50,0,-.8),(-.2,0,0),(.37,.08,0)]:
        for m in [(.35,.55,.25),(.24,-.3,.33),(-.36,.5,.43),(.55,.4,-.21)]:
            yield [0,t,c,*m,0,0,0,z]

def main():
    with ThreadPoolExecutor(6) as pool, (ROOT/"data/panel.jsonl").open("w") as f:
        for i,r in enumerate(pool.map(pair,panel())):
            print(json.dumps(r,allow_nan=False),file=f,flush=True)
            print(i,r["geometry"],[(a["status"],round(a.get("mean_mm",0),4)) for a in r.get("runs",[])],flush=True)

if __name__=="__main__":
    main()
