"""One full symmetric audit on the exact feasible increment, with fixed active cells."""
from isolate import *

def main():
    plans=[read(OUT/'plans'/(t+'_diag.json')) for t in targets()]
    # Prefer a baseline with no 009 strain / occupied depth violations. Never choose on J.
    eligible=[p for p in plans if p['feasible']]
    if not eligible:raise RuntimeError('no admissible increment')
    p=min(eligible,key=lambda p:sum(not result(p['base'])['checks'][k] for k in ['det','occupied']))
    a=audit_direction(p)
    if not a['passed'] and a['step']>=1.e-7:
        audit_direction(p,'_small',.1)

if __name__=='__main__':main()
