"""Post hoc comparison of the best surviving alternative field representation."""
import json
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
from review import REVIEW, DATA, simulate_set, dump
from crosscheck import run,VIEWS
from solid import ROOT

def main():
    import csv
    best = json.loads((DATA/"selected.json").read_text())
    records = json.loads((DATA/"shortlist.json").read_text())
    ranking = list(csv.DictReader((REVIEW/"ranking.csv").open()))
    alt = next(r for r in ranking if r["valid"]=="True" and
               ((records[r["digest"]]["group"]=="E")!=(best["group"]=="E")))
    candidate = records[alt["digest"]]
    dump(DATA/"reserve.json",candidate)
    print("reserve",alt,flush=True)
    with ProcessPoolExecutor(2) as pool:
        tasks = [pool.submit(run,candidate,e) for e in VIEWS]
        simulate_set({alt["digest"]:candidate},dict(finer=dict(div=4),
            middle=dict(div=2,mu=.365),heavy=dict(div=2,heavy=1.5),stiff=dict(div=2,stiff=2.,scale=.6)),
            "reserve.jsonl",threads=3)
        with (REVIEW/"reserve_mpm.jsonl").open("w") as f:
            for job in tasks:
                r = job.result(timeout=600)
                print(r["digest"],r["env"],r["status"],r.get("mean_mm"),flush=True)
                print(json.dumps(r,allow_nan=False),file=f,flush=True)
if __name__=="__main__":
    main()
