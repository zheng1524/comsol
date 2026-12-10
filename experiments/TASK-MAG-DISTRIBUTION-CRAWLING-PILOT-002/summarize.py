"""Collect every attempted solve, including short failed runs, into the public ledger."""
import argparse
import csv
import json
from pathlib import Path
from compare import SUITES,gate

def collect(folder):
    rows=[]
    for path in sorted(folder.glob("*.json")):
        row=json.loads(path.read_text(encoding="utf8"))
        if "case" in row:
            rows.append(row)
    with (folder/"ledger.jsonl").open("w",encoding="utf8",newline="\n") as f:
        for row in rows:
            f.write(json.dumps(row,ensure_ascii=True,separators=(",",":"))+"\n")
    keys=["case","strategy","env","level","design_sha","drive","mu","refine","dt_s","warm","cycles",
          "viscosity_Pa_s","period_s","status","mean_mm","cumulative_mm","step_mm","switching_cycles",
          "peak_module_strain","max_neighbor_ratio","steps","forwards","wall_s"]
    with (folder/"summary.csv").open("w",encoding="utf-8-sig",newline="") as f:
        writer=csv.DictWriter(f,keys,extrasaction="ignore",lineterminator="\n")
        writer.writeheader()
        for r in rows:
            writer.writerow({"period_s":0.12,"viscosity_Pa_s":0.,**r})
    stats=dict(submissions=len(rows),forward_solves=sum(r["forwards"] for r in rows),
               forward_steps=sum(r["steps"] for r in rows),sum_call_seconds=sum(r["wall_s"] for r in rows),
               formal_candidates=0, retries=sum(r["retries"] for r in rows),suites={})
    for key,names in SUITES.items():
        checks,_,tol=gate(folder,names)
        stats["suites"][key]=dict(checks=checks,tolerance_mm=tol,ready=all(checks.values()))
    (folder/"cost.json").write_text(json.dumps(stats,indent=2),encoding="utf8")
    print(stats)


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("folder",type=Path)
    collect(parser.parse_args().folder)

