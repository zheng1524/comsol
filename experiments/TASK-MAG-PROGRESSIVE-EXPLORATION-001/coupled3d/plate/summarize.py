"""Audit saved model dimension, solver trace and candidate outputs; export portable evidence."""
import argparse
import csv
import json
from pathlib import Path
import re
from xml.etree import ElementTree as ET
from zipfile import ZipFile


def details(path,record):
    model=path/record["models"][0]
    with ZipFile(model) as z:
        r=ET.fromstring(z.read("dmodel.xml"))
    dim=r.find(".//GeomSequence[@tag='geom1']/sdim")
    physics={n.get("op") for n in r.iter("Physics")}
    if dim is None or dim.text!="3" or not {"SolidMechanics","MagnetostaticsNoCurrents"}<=physics:
        raise ValueError(f"unexpected model in {path.name}")
    assert r.find(".//MultiphysicsCoupling[@op='MagneticForces']") is not None
    assert r.find(".//CommonFeature[@op='DeformingDomain']") is not None
    log=(path/"batch.log").read_bytes().decode("gb18030",errors="replace")
    dof=re.search(r"(?:求解的自由度数[：:]\s*|Number of degrees of freedom solved for:\s*)([0-9,]+)",log,re.I)
    iterations=re.findall(r"(?:分离式求解器迭代|Segregated solver iteration)\s+(\d+)",log,re.I)
    if not dof or not iterations:
        raise ValueError(f"missing solver evidence in {path.name}")
    return {"dimension":int(dim.text),"dof":int(dof[1].replace(",","")),
            "segregated_iterations":int(iterations[-1]),"model_bytes":model.stat().st_size}


def main():
    p=argparse.ArgumentParser()
    p.add_argument("runs",type=Path)
    p.add_argument("output",type=Path)
    args=p.parse_args()
    paths=sorted(args.runs.glob("*/record.json"))
    rows=[]
    public=[]
    for path in paths:
        record=json.loads(path.read_text())
        row={"id":record["case"]["id"],"status":record["status"],"wall_s":record["wall_s"]}
        if record["status"]=="solved":
            metrics=record["metrics"]
            row.update(metrics)
            row.update(details(path.parent,record))
            row["gap_minus_max_w_mm"]=metrics["gap_mm"]-metrics["max_w_mm"]
            if not record["case"].get("control",False):
                f=metrics["full_magnetic_Fz_N"]
                row["force_difference_pct"]=100*abs(f-metrics["full_support_minus_Rz_N"])/abs(f)
            if "target_w_mm" in record["case"]:
                target=record["case"]["target_w_mm"]
                row.update(target_w_mm=target,target_error_pct=100*(metrics["max_w_mm"]/target-1))
        else:
            row["reason"]=record["reason"]
        rows.append(row)
        public.append({**record,"audit":row})
    if not rows:
        raise ValueError("no evaluation records")
    args.output.mkdir(parents=True,exist_ok=True)
    fields=list(dict.fromkeys(k for row in rows for k in row))
    with (args.output/"candidates.csv").open("w",encoding="utf-8-sig",newline="") as f:
        w=csv.DictWriter(f,fields)
        w.writeheader()
        w.writerows(rows)
    (args.output/"records.json").write_text(json.dumps(public,indent=2),encoding="utf8")
    print(f"Archived {len(rows)} candidate and diagnostic evaluations")


if __name__=="__main__":
    main()
