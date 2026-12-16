"""Additional time-convergence diagnostic, isolated from the 003.1 controller."""
import argparse
from pilot import HERE,load,must,fingerprint
from solve import case,ZERO
from batch import run

def main(names,resume=False):
    plan=load(HERE/"protocol.json")
    out=HERE/"results"
    must(load(out/"lock.json")["files"]==fingerprint(),"frozen files changed")
    for g in names:
        if g=="B":
            z=ZERO
        else:
            h=load(out/"history.json")[g]
            z=load(out/"centers.json")[g]
            must(g in plan["methods"] and len(h["updates"])==plan["rounds"] and h["center"]==z,"unfrozen center")
        name=g+"_quarter"
        cfg=case(name,z,group=g,seed=plan["seed"],env_id="nominal",side="extra",sub=8)
        run(name,[cfg],resume=resume,cores=1)
if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("names",nargs="+",choices=list("BAFDN"))
    p.add_argument("--resume",action="store_true")
    a=p.parse_args()
    main(a.names,a.resume)
