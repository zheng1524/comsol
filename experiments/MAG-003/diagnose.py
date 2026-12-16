import json
from concurrent.futures import ThreadPoolExecutor, as_completed
import numpy as np
from solid import C, ROOT, simulate, VIEWS, project, magnetic, grid
from fields import decode, fixed

DATA = ROOT / "data"
def jobs(items, filename, threads=6):
    with ThreadPoolExecutor(threads) as pool, (DATA/filename).open("w") as f:
        queue = {pool.submit(simulate,a,e,**kw):(i,e,name) for i,a,e,name,kw in items}
        for task in as_completed(queue):
            i,e,name = queue[task]
            r = task.result()
            print(json.dumps(dict(case=i,test=name,**r),allow_nan=False),file=f,flush=True)
            print(i,e,name,r["status"],round(r.get("mean_mm",0.),4),round(r["wall_s"],1),flush=True)

def basics():
    tests = {}
    m,Bx,By = 55000.,.002,.0045
    for rot in (False,True):
        errors = []
        for angle in (-1.1,0.,.73):
            def W(F):
                a,b,c,d = F.ravel()
                if not rot:
                    return -m*(a*Bx+c*By)
                return -m*((a+d)*Bx+(c-b)*By)/np.hypot(a+d,c-b)
            cos,sin = np.cos(angle),np.sin(angle)
            A = np.array([[cos,-sin],[sin,cos]])
            P = np.array(magnetic(*A.ravel(),m,Bx,By,rot)).reshape(2,2)
            torque = -(P*(np.array([[0,-1],[1,0]])@A)).sum()
            assert abs(torque-m*(By*cos-Bx*sin))<1e-10
            F = A@np.array([[1.1,.12],[.12,.97]])
            P = np.array(magnetic(*F.ravel(),m,Bx,By,rot))
            for p,H in zip(P,np.eye(4).reshape(4,2,2)):
                errors.append(abs(p-(W(F+1e-6*H)-W(F-1e-6*H))/2e-6))
        assert max(errors)<1e-6
        tests["grad_Pa_"+("R" if rot else "F")] = max(errors)
    for ratio in (.20,.55,.80):
        vx = 0.
        for _ in range(1000):
            vx,vy,_ = project(0.,vx+ratio*.001,-.001,.001,.55)
        assert abs(vx-max(0.,ratio-.55))<1e-10 and vy==0.
        tests[f"slide_{ratio}_m_s"] = vx
    assert project(0.,.1,.1,.001,.55)==(.1,.1,0.)
    assert project(.01,.1,-.1,.001,.55)==(.1,-.1,0.)
    tests.update(separating=True,free_approach=True)
    return tests

def main():
    tests = basics()
    panel = list(map(json.loads,(DATA/"panel.jsonl").read_text().splitlines()))
    runnable = [i for i,p in enumerate(panel) if p.get("runs") and
                all(r["status"]=="ok" and min(r["step_mm"])>0 for r in p["runs"])]
    print("positive",runnable)
    items = []
    for i in runnable:
        a = np.array(panel[i]["labels"])
        for e in VIEWS:
            for name,kw in [("mesh",dict(div=2)),("half",dict(scale=.5)),("long",dict(cycles=10))]:
                items.append((i,a,e,name,kw))
    a = np.array(panel[9]["labels"])
    for name,kw in [("off",dict(amp=0.)),("free",dict(mu=0.)),("heavy",dict(heavy=1.5)),
                    ("stiff",dict(stiff=2.,scale=.6)),("repeat",{})]:
        items.append((9,a,"ref",name,kw))
    jobs(items,"pilot_checks.jsonl")
    tests["mass_mg"] = grid(a,1)[3].sum()*1e6
    (DATA/"unit.json").write_text(json.dumps(tests,indent=2))
    print(tests)

if __name__=="__main__":
    main()
