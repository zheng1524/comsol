"""Post-hoc verification recorded separately; no results enter the BO budgets."""
import csv
import json
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"src"))
from beam import CONFIG, ROOT, evaluate

def save(name,rows):
    with (ROOT/"results/main"/name).open("w",encoding="utf-8-sig",newline="") as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)

all_rows=[]
best_global=None
for path in sorted((ROOT/"results/main").glob("*.jsonl")):
    records=[json.loads(l) for l in path.read_text().splitlines()]
    finalists=sorted((r for r in records if r["feasible"]),key=lambda r:-r["J"])[:10]
    if best_global is None or finalists[0]["J"]>best_global["J"]:
        best_global=finalists[0]
    for rank,r in enumerate(finalists,1):
        fine=evaluate(r["x"],dict(CONFIG,N=384))
        all_rows.append(dict(run_id=r["run_id"],i=r["i"],rank=rank,coarse_J=r["J"],coarse_sag=r["sag"],
                             fine_J=fine["J"],fine_sag=fine["sag"],fine_strain=fine["strain"],
                             fine_feasible=fine["feasible"],fine_solve_s=fine["solve_s"]))
save("top10_refined.csv",all_rows)
layout=[]
for label,x in [("uniform",[0,0]),(best_global["run_id"],best_global["x"])]:
    for delta in [-1,0,1]:
        y=[delta,*x[1:]]
        r=evaluate(y)
        layout.append(dict(thickness_source=label,d_mm=r["d"]*1000,centers_mm=[u*1000 for u in r["centers"]],
                           off_mm=r["tip_off"]*1000,on_mm=r["tip_on"]*1000,sag=r["sag"],
                           strain=r["strain"],feasible=r["feasible"]))
save("spacing_diagnostic.csv",layout)
print("Recorded",len(all_rows),"fine-mesh rechecks and",len(layout),"spacing diagnostics")
