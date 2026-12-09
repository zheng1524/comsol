"""Compile independent COMSOL angle PDE inputs from interface-resolved section data."""
from pathlib import Path
import json
from prepare import c, ROOT

def build(name):
    folder=ROOT/"comsol"
    spec=json.loads((folder/(name+".input.json")).read_text())
    nodes=spec["vertices"]
    d=spec["sections"]
    tail=0.
    expr="0[N]"
    for i in reversed(range(len(nodes)-1)):
        q=d["masslin"][i]*c["g"]
        piece=f"({tail:.16g}[N]+{q:.16g}[N/m]*({nodes[i+1]:.16g}[m]-x))"
        expr=f"if(x<{nodes[i+1]:.16g}[m],{piece},{expr})"
        tail+=q*(nodes[i+1]-nodes[i])
    lines=[line.strip().replace("X<","x<") for line in (folder/(name+".java")).read_text().splitlines()
           if 'variable("section").set' in line]
    lines.append(f'm.component("c").variable("section").set("Wtail","{expr}");')
    lines.append(f'm.component("c").variable("section").set("Lbeam","{c["L"]}[m]");')
    text=(folder/"weak.java.in").read_text()
    for key,val in {"CLASSNAME":"Weak"+name,"SECTION_VARIABLES":"\n        ".join(lines),
                    "VERTICES":",".join(format(x,'.16g') for x in nodes),"FIELD":str(c["B"]),
                    "MAGNETIZATION":str(c["Mr"])}.items():
        text=text.replace(key,val)
    (folder/("Weak"+name+".java")).write_text(text,encoding="ascii")

if __name__=="__main__":
    for case in ("UniformBeam","DirectBeam","ProgressiveBeam"):
        build(case)
