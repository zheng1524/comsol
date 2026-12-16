"""Additional tests requested by the numerical discrepancies, never fed back to the optimizer."""
import json
import numpy as np
from diagnose import jobs
from review import DATA,REVIEW,TRACK,START,idof,dump
from solid import VIEWS
from numba import njit

@njit(cache=True)
def crossings(xy,edges):
    for f in range(len(xy)):
        for k in range(len(edges)):
            a,b = edges[k]
            x,y = xy[f,a]
            u,v = xy[f,b]
            for m in range(k):
                c,d = edges[m]
                if a==c or a==d or b==c or b==d: continue
                r,s = xy[f,c]
                p,q = xy[f,d]
                if (max(x,u)<min(r,p) or max(r,p)<min(x,u) or
                    max(y,v)<min(s,q) or max(s,q)<min(y,v)): continue
                v1 = (u-x)*(s-y)-(v-y)*(r-x)
                v2 = (u-x)*(q-y)-(v-y)*(p-x)
                v3 = (p-r)*(y-s)-(q-s)*(x-r)
                v4 = (p-r)*(v-s)-(q-s)*(u-r)
                if v1*v2<=0 and v3*v4<=0: return f
    return -1

def verify():
    outcome = []
    for path in sorted(TRACK.glob("*fine.npz")):
        z = np.load(path)
        edges = set()
        for cell in z["cells"]:
            for a,b in zip(cell,np.roll(cell,-1)):
                if (b,a) in edges: edges.remove((b,a))
                else: edges.add((a,b))
        r = int(crossings(z["xy_mm"].astype(float),np.array(list(edges))))
        assert r==-1
        pos = z["xy_mm"]
        mass = z["mass_kg"]
        com = np.einsum("fni,n->fi",pos,mass)/mass.sum()
        assert abs(com-z["com_mm"]).max()<2e-6
        mu = .18 if "-low-" in path.name else .55
        j = z["impulse_Ns"]
        assert (j[:,:,1]>=0).all() and (abs(j[:,:,0])<=mu*j[:,:,1]+1e-15).all()
        outcome.append(dict(file=path.name,frames=len(pos),boundary_edges=len(edges),first_crossing=r,
               max_COM_diff_mm=abs(com-z["com_mm"]).max(),min_y_mm=float(pos[:,:,1].min()),friction_bound=True))
    dump(REVIEW/"trace_checks.json",outcome)

def main():
    verify()
    test = json.loads((REVIEW/"changes.json").read_text())
    b = json.loads((DATA/"reserve.json").read_text())
    queue = [(idof(b),np.array(b["labels"]),e,"ten_fine",dict(div=4,cycles=10)) for e in VIEWS]
    for k in ["B_no_basis","B_reset_layout","B_no_magnetic_residual"]:
        queue.extend((k,np.array(test[k]["labels"]),e,"fine_intervention",dict(div=3)) for e in VIEWS)
    jobs(queue,"review/confirm.jsonl")
if __name__=="__main__":
    main()
