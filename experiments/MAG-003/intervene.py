"""Explanatory post hoc checks. No modification of the search archive or print choice."""
from copy import deepcopy
import json
import numpy as np
from fields import decode,fixed
from solid import simulate,VIEWS
from review import DATA
from review import START,REVIEW,dump
from diagnose import jobs

def main():
    trials = {}
    queue = []
    for label,name in [("A","selected"),("B","reserve")]:
        r = json.loads((DATA/(name+".json")).read_text())
        reference = np.array(r["labels"])
        for mode in ["no_basis","reset_layout","both","no_body_residual","no_magnetic_residual"]:
            d = deepcopy(r["genome"])
            if mode in ("no_basis","both"):
                d["basis"] = []
            if mode in ("reset_layout","both"):
                d["p"][6:] = START["genome"]["p"][6:]
            if "residual" in mode:
                for b in d["basis"]:
                    b[4 if mode=="no_body_residual" else 5] = 0.
            a,rec = decode(d)
            key = label+"_"+mode
            rec["changed_cells"] = int(np.sum(a!=reference))
            trials[key] = rec
            if rec["geometry"]=="ok" and rec["changed_cells"]>0:
                queue.extend((key,a,e,"diagnostic",dict(div=2)) for e in VIEWS)
    # Numerical and exact geometry inheritance at each resolution of the fixed dictionary.
    for n in (10,18,26):
        a,r = decode(fixed(np.pad(START["genome"]["p"],(0,n-10))))
        assert r["design_sha"]==START["design_sha"]
        queue.append(("extend_"+str(n),a,"ref","inherit",{}))
    dump(REVIEW/"changes.json",trials)
    jobs(queue,"review/interventions.jsonl")
    records = list(map(json.loads,(REVIEW/"interventions.jsonl").read_text().splitlines()))
    assert all(t["step_mm"]==START["runs"][0]["step_mm"] for t in records if t["test"]=="inherit")
if __name__=="__main__":
    main()
