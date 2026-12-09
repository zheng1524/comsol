"""Run from project root: python checks/quick.py"""
import json
import sys
from copy import deepcopy
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"src"))
from beam import CONFIG, ROOT, section, evaluate, equilibrium, centerline, np

def run():
    c = CONFIG
    report = {}
    n, L = c["N"], c["L"]
    K = np.full(n,1e-5)
    q, tau = 1e-6, 3e-8
    expected = {"straight":0., "gravity":-q*L**4/(8*K[0]), "couple":tau*L**3/(3*K[0])}
    for key,Q,T in [("straight",0.,0.),("gravity",q,0.),("couple",0.,tau)]:
        th,log = equilibrium(K,np.full(n,Q/c["g"]),np.full(n,T),c,np.zeros(n+1))
        x,y = centerline(th,L/n)
        err = abs(y[-1]-expected[key])/(abs(expected[key]) or 1)
        report[key] = dict(observed=y[-1],expected=expected[key],error=err,**log)
        assert log["converged"] and err<0.0001
    for old,new in (([.35,-.4],[.35,-.4,0,0]),([.35,-.4,.6,-.5],[.35,-.4,.6,-.5,0,0,0,0])):
        a,b = section(old,c),section(new,c)
        assert all(np.array_equal(i,j) for i,j in zip(a[:3],b[:3])) and a[3]==b[3]
        a,b = evaluate(old,c,True),evaluate(new,c,True)
        for r in (a,b):
            r.pop("solve_s")
        assert a==b
        report["inherit_"+str(len(new))] = dict(max_abs_difference=0,volume=a["volume"],J=a["J"],constraints=a["constraints"])
    baseline=[0.,0.]
    test=[-.6,-.85,.65,-.4,.8,-.25,.4,-.6]
    for label,z in [("baseline",baseline),("bent",test)]:
        vals=[evaluate(z,dict(c,N=N)) for N in (96,192,384)]
        report["mesh_"+label]=[{k:r[k] for k in ("J","sag","strain","tip_off","tip_on","status")} for r in vals]
        assert max(abs(vals[0][k]-vals[-1][k]) for k in ("J","sag","strain"))<.002
    a=evaluate(test,c)
    assert a["J"]==evaluate(test,c)["J"]
    # Force the left edge of the PCB exactly onto a mesh node, then straddle it.
    from beam import placement
    def edge(z):
        lengths,_,_,centers=placement([z],c)
        return centers[1]-lengths[1]/2
    middle=round(edge(0)/(L/n))*L/n
    coordinate=(middle-edge(0))/(edge(1)-edge(0))
    continuous={}
    for key,idx in [("spacing",0),("thickness",1)]:
        z=np.array([coordinate,-.22])
        pairs=[]
        for eps in (1e-3,1e-5,1e-7):
            perturb=np.eye(2)[idx]*eps
            r,s=evaluate(z-perturb,c),evaluate(z+perturb,c)
            pairs.append(abs(r["J"]-s["J"]))
        assert pairs[-1]<pairs[0]/1000 and pairs[0]<.001
        continuous[key]=pairs
    report["perturbation"]=dict(pcb_edge=middle,coordinate=coordinate,dJ=continuous)
    # Scale both densities together: center fractions and module intervals stay fixed.
    diagnostics={}
    for key,fac in [("density",1.),("density",1.5),("E",.5),("E",2.)]:
        variant=deepcopy(c)
        for m in variant["modules"]:
            m[key]*=fac
        r=evaluate(baseline,variant)
        diagnostics[f"{key}x{fac}"]={k:r[k] for k in ("centers","mass","tip_off","J","strain")}
    assert diagnostics["densityx1.5"]["tip_off"]<diagnostics["densityx1.0"]["tip_off"]
    assert diagnostics["Ex2.0"]["tip_off"]>diagnostics["Ex0.5"]["tip_off"]
    report["module_diagnostics"]=diagnostics
    report["field_gravity"]={}
    for B,g in [(0.03,c["g"]),(0.05,c["g"]),(c["B"],.8*c["g"]),(c["B"],1.2*c["g"])]:
        r=evaluate(baseline,dict(c,B=B,g=g))
        report["field_gravity"][f"B={B},g={g}"]={k:r[k] for k in ("sag","J","strain","feasible")}
    bad=evaluate([0.,1.1],c)
    assert bad["status"]=="geometry" and bad["J"] is None
    mech=evaluate([0.,-.9],c)
    assert mech["status"]=="mechanical" and not mech["feasible"]
    failed=evaluate(baseline,dict(c,max_newton=0))
    assert failed["status"]=="numerical" and failed["J"] is None
    report["status_checks"]=[{k:r[k] for k in ("status","reason","J","feasible")} for r in (bad,mech,failed)]
    assert evaluate(baseline,c)["feasible"]
    return report

if __name__=="__main__":
    result=run()
    (ROOT/"results/quick.json").write_text(json.dumps(result,indent=2),encoding="utf8")
    print("PASS",", ".join(result))
