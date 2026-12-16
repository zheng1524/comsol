"""Prespecified print choices stay fixed. Examine a denser friction sweep and field errors."""
import json,numpy as np
from diagnose import jobs
from review import DATA,START,REVIEW,idof
from solid import VIEWS

def main():
    queue = []
    for n in ("selected","reserve"):
        record = json.loads((DATA/(n+".json")).read_text())
        a = np.array(record["labels"])
        k = idof(record)
        for mu in (.22,.27,.32,.41,.46,.51):
            queue.append((k,a,"ref","sweep",dict(div=2,mu=mu)))
        for e in VIEWS:
            for amp in (.9,1.1):
                queue.append((k,a,e,"field",dict(div=2,amp=amp)))
            for eta in (.6,1.):
                queue.append((k,a,e,"viscosity",dict(div=2,viscosity=eta)))
    jobs(queue,"review/stress.jsonl")
if __name__=="__main__":
    main()
