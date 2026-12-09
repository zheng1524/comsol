"""Emit independent cross-section expressions from physical dimensions, with material interfaces in the mesh."""
import json
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"src"))
from beam import CONFIG as c, ROOT, evaluate

def export(name,x,source):
    rec=evaluate(x)
    H,W,t=c["H"],c["W"],c["shell"]
    mods=c["modules"]
    intervals=[(p-m["length"]/2,p+m["length"]/2) for m,p in zip(mods,rec["centers"])]
    nodes=sorted(set([c["L"]*i/8 for i in range(9)]+[p for pair in intervals for p in pair]))
    values={s:[] for s in ("EIsec","EAsec","masslin","Amag")}
    for lo,hi in zip(nodes,nodes[1:]):
        s=(lo+hi)/2
        h=rec["h"][min(7,int(8*s/c["L"]))]
        mod=next((m for m,(a,b) in zip(mods,intervals) if a<s<b),None)
        Ag=(W-2*t)*(H-2*t)
        Ig=(W-2*t)*(H-2*t)**3/12
        shellA=W*H-Ag
        shellI=W*H**3/12-Ig
        Am=c["w_mag"]*h
        Im=c["w_mag"]*h**3/12
        parts=[(shellA,shellI,c["E_shell"],c["rho_shell"]),(Am,Im,c["E_mag"],c["rho_mag"])]
        Ag-=Am
        Ig-=Im
        if mod:
            A=mod["height"]*mod["width"]
            I=A*mod["height"]**2/12
            parts.append((A,I,mod["E"],mod["density"]))
            Ag-=A
            Ig-=I
        parts.append((Ag,Ig,c["E_gel"],c["rho_gel"]))
        for key,v in zip(values,(sum(I*E for A,I,E,r in parts),sum(A*E for A,I,E,r in parts),
                                 sum(A*r for A,I,E,r in parts),Am)):
            values[key].append(v)
    def fmt(v):
        return format(v,'.16g')
    def assign(key,expression):
        return 'm.component("c").variable("section").set("'+key+'","'+expression+'");'
    defs=[assign("Asec",fmt(W*H)+"[m^2]")]
    for (key,vals),unit in zip(values.items(),["N*m^2","N","kg/m","m^2"]):
        expr=fmt(vals[-1])
        for j in reversed(range(len(vals)-1)):
            if vals[j]!=vals[j+1]:
                expr="if(X<"+fmt(nodes[j+1])+"[m],"+fmt(vals[j])+","+expr+")"
        defs.append(assign(key,"("+expr+")*1["+unit+"]"))
    folder=ROOT/"comsol"
    text=(folder/"template.java.in").read_text()
    for key,value in {"CLASSNAME":name,"VERTICES":",".join(map(fmt,nodes)),"SECTION_VARIABLES":"\n        ".join(defs),
                      "FIELD":fmt(c["B"]),"MAGNETIZATION":fmt(c["Mr"]),"GRAVITY":fmt(c["g"])}.items():
        text=text.replace(key,value)
    (folder/(name+".java")).write_text(text,encoding="ascii")
    (folder/(name+".input.json")).write_text(json.dumps(dict(x=x,source=source,vertices=nodes,sections=values,
              reference={k:rec[k] for k in ("tip_off","tip_on","J","sag","strain","h","centers")}),indent=2))

if __name__=="__main__":
    export("UniformBeam",[0,0],"common baseline")
    for strategy,name in [("direct8","DirectBeam"),("progressive","ProgressiveBeam")]:
        file=ROOT/f"results/main/{strategy}-11.jsonl"
        rows=[json.loads(l) for l in file.read_text().splitlines()]
        if len(rows)!=200:
            raise RuntimeError("complete the main run first")
        best=max((r for r in rows if r["feasible"]),key=lambda r:r["J"])
        export(name,best["x"],f"{file.name} evaluation {best['i']}")
