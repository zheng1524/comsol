"""Re-evaluate each recorded design on 96 and 384 cells; compare all five load steps."""
import csv
import argparse
import json
import re
import sys
from pathlib import Path
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"src"))
from beam import ROOT, CONFIG, section, equilibrium, centerline

folder=ROOT/"comsol"
parser=argparse.ArgumentParser()
parser.add_argument("--suffix",default="_check",help="output suffix passed to probe.ps1")
suffix=parser.parse_args().suffix
rows=[]
cost=[]
for name in ("UniformBeam","DirectBeam","ProgressiveBeam"):
    input_data=json.loads((folder/f"{name}.input.json").read_text())
    log=(folder/f"Weak{name}{suffix}.batch.log").read_text(encoding="utf-8-sig")
    tips=np.array([list(map(float,m)) for m in re.findall(r"^BEAM_TIP (\S+) (\S+) (\S+)",log,re.M)])
    assert len(tips)==5 and np.allclose(tips[:,0],CONFIG["fractions"])
    data={n:[] for n in (96,384)}
    for N,values in data.items():
        c=dict(CONFIG,N=N)
        K,line,area,_=section(input_data["x"],c)
        theta=np.zeros(N+1)
        for fraction in c["fractions"]:
            theta,info=equilibrium(K,line,c["Mr"]*area*c["B"]*fraction,c,theta)
            assert info["converged"]
            X,Y=centerline(theta,c["L"]/N)
            values.append((X[-1]-c["L"],Y[-1]))
    for (frac,dx,y),low,high in zip(tips,data[96],data[384]):
        rows.append(dict(case=name,field_mT=frac*CONFIG["B"]*1000,comsol_dx_mm=dx*1000,
                         comsol_y_mm=y*1000,rod96_y_mm=low[1]*1000,rod384_y_mm=high[1]*1000,
                         dy96_um=(y-low[1])*1e6,dy384_um=(y-high[1])*1e6,
                         dx96_um=(dx-low[0])*1e6))
    timing=json.loads((folder/f"Weak{name}{suffix}.timing.json").read_text(encoding="utf-8-sig"))
    phases=dict((k,float(v)) for k,v in re.findall(r"^PHASE (\w+) (\S+)",log,re.M))
    assert timing["expected_output"] and (folder/f"Weak{name}{suffix}_Elastica.mph").stat().st_size>10000
    cost.append(dict(case=name,compile_s=timing["compile_s"],wall_s=timing["wall_s"],**phases))
csv_suffix="" if suffix=="_check" else suffix
for path,items in [(folder/f"tips{csv_suffix}.csv",rows),(folder/f"cost{csv_suffix}.csv",cost)]:
    with path.open("w",encoding="utf-8-sig",newline="") as f:
        writer=csv.DictWriter(f,list(items[0]))
        writer.writeheader()
        writer.writerows(items)
print("Maximum absolute tip-y differences (micrometres):",max(abs(r["dy96_um"]) for r in rows),max(abs(r["dy384_um"]) for r in rows))
