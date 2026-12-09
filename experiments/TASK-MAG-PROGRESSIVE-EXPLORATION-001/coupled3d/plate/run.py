"""Run one independent cold COMSOL solve per plate candidate on Windows."""
import argparse
import hashlib
import json
import math
from pathlib import Path
import re
import subprocess
import time

HERE = Path(__file__).resolve().parent
TEMPLATE = HERE / "PlateCase.java.in"
KEYS = ["gap_mm", "plate_mm", "max_w_mm", "mean_plate_B_T", "max_mises_MPa",
        "full_magnetic_Fz_N", "full_support_minus_Rz_N", "load_and_mesh_s", "solve_s"]


def invoke(cmd, folder, log, timeout):
    start = time.perf_counter()
    with log.open("wb") as stream:
        process = subprocess.Popen(cmd, cwd=folder, stdout=stream, stderr=subprocess.STDOUT)
        try:
            code = process.wait(timeout=timeout)
        except subprocess.TimeoutExpired:
            subprocess.run(["taskkill", "/PID", str(process.pid), "/T", "/F"],
                           capture_output=True, timeout=30)
            process.wait(timeout=30)
            raise RuntimeError(f"timeout after {timeout} s")
    return code, time.perf_counter()-start


def run_case(case, root, source, output):
    folder = output / case["id"]
    folder.mkdir(parents=True, exist_ok=False)
    record = {"case": case, "model_sha256": hashlib.sha256(source.read_bytes()).hexdigest(),
              "template_sha256": hashlib.sha256(TEMPLATE.read_bytes()).hexdigest(), "status": "failed"}
    java = TEMPLATE.read_text(encoding="utf-8")
    with_view=case.get("surface",False)
    view_template=HERE/"PlateView.java.in"
    if with_view:
        record["view_sha256"]=hashlib.sha256(view_template.read_bytes()).hexdigest()
    for token, value in {"@MODEL@":json.dumps(source.as_posix()), "@GAP@":str(case["gap_mm"]),
                         "@THICKNESS@":str(case["plate_mm"]), "@CONTROL@":str(case.get("control",False)).lower(),
                         "@ACCURACY@":str(case.get("mesh_accuracy",0)),
                         "@VIEW_METHOD@":view_template.read_text(encoding="ascii") if with_view else "",
                         "@VIEW_CALL@":"addView(model);" if with_view else ""}.items():
        java = java.replace(token,value)
    (folder/"PlateCase.java").write_text(java,encoding="ascii")
    bin_dir = root/"bin"/"win64"
    start = time.perf_counter()
    try:
        code, elapsed = invoke([str(bin_dir/"comsolcompile.exe"),"PlateCase.java"],
                               folder,folder/"compile.log",120)
        record.update(compile_exit=code,compile_s=elapsed)
        if code or not (folder/"PlateCase.class").exists():
            raise RuntimeError("compilation failed; see compile.log")
        code, elapsed = invoke([str(bin_dir/"comsolbatch.exe"),"-np","1","-inputfile","PlateCase.class",
                                "-outputfile","solved.mph"],folder,folder/"batch.log",900)
        record.update(batch_exit=code,batch_s=elapsed)
        raw = (folder/"batch.log").read_bytes()
        matches = re.findall(rb"(?m)^PLATE_RESULT ([^\r\n]+)",raw)
        models = sorted(f.name for f in folder.glob("solved*.mph") if f.stat().st_size>10000)
        if code or len(matches)!=1 or not models:
            raise RuntimeError("missing successful result or saved model; see batch.log")
        if with_view and not re.search(rb"(?m)^PLATE_VIEW \d+",raw):
            raise RuntimeError("field evaluation did not finish; see batch.log")
        values = list(map(float,matches[0].split()))
        if len(values)!=len(KEYS) or not all(map(math.isfinite,values)):
            raise RuntimeError("bad result format")
        metrics = dict(zip(KEYS,values))
        for key in ("gap_mm","plate_mm"):
            if not math.isclose(case[key],metrics[key],rel_tol=1e-8):
                raise RuntimeError("evaluated geometry differs from candidate")
        record.update(status="solved",metrics=metrics,models=models)
    except (RuntimeError, OSError, subprocess.SubprocessError) as error:
        record["reason"]=str(error)
    record["wall_s"]=time.perf_counter()-start
    (folder/"record.json").write_text(json.dumps(record,indent=2),encoding="utf8")
    print(json.dumps(record,ensure_ascii=True),flush=True)
    return record["status"]=="solved"


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--root",required=True,type=Path,help="COMSOL 6.1 Multiphysics installation")
    parser.add_argument("--out",required=True,type=Path)
    parser.add_argument("--designs",type=Path,default=HERE/"cases.json",help="JSON list of candidates")
    parser.add_argument("--cases",nargs="+",help="IDs in the design file; default is all")
    args=parser.parse_args()
    root=args.root.resolve()
    source=root/"applications"/"Structural_Mechanics_Module"/"Magnetomechanics"/"plate_deflected_by_magnet.mph"
    if not source.is_file():
        raise SystemExit("COMSOL application model is missing")
    cases=json.loads(args.designs.read_text(encoding="utf8"))
    by_id={case["id"]:case for case in cases}
    if not by_id or len(by_id)!=len(cases):
        raise SystemExit("candidate IDs must be unique and nonempty")
    for name,case in by_id.items():
        if not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_-]*",name):
            raise SystemExit("invalid candidate ID")
        for key in ("gap_mm","plate_mm"):
            value=case[key]
            if type(value) not in (int,float) or not math.isfinite(value) or value<=0:
                raise SystemExit(f"{name}: {key} must be finite and positive")
        for key in ("control","surface"):
            if key in case and type(case[key]) is not bool:
                raise SystemExit(f"{name}: invalid {key} switch")
        accuracy=case.get("mesh_accuracy",0)
        if type(accuracy) not in (int,float) or not 0<=accuracy<=1:
            raise SystemExit(f"{name}: mesh_accuracy must be in [0,1]")
    chosen=[by_id[name] for name in (args.cases or by_id)]
    status=[run_case(case,root,source,args.out.resolve()) for case in chosen]
    return int(not all(status))

if __name__=="__main__":
    raise SystemExit(main())
