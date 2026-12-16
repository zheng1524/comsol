"""Run an isolated interface check or reopen one solved MPH, without recomputing it."""
from pathlib import Path
from hashlib import sha256
import json,sys,time,subprocess
from zipfile import ZipFile
from solve import HERE,BIN,digest

def parts(p):
    with ZipFile(p) as z:
        return {k:sha256(z.read(k)).hexdigest() for k in z.namelist()
                if k.startswith("solution") and k.endswith(".mphbin")}

def main(task,name,file=None):
    if task not in ("Probe","Adjoint","reopen") or not name.isidentifier():raise ValueError("mode/label")
    d=HERE/"local"/name
    d.mkdir(parents=True,exist_ok=False)
    row=dict(task=task)
    def invoke(s,cmd):
        t=time.perf_counter()
        with (d/(s+".log")).open("wb") as log:
            p=subprocess.run([str(BIN/cmd[0]),*cmd[1:]],stdout=log,stderr=subprocess.STDOUT,cwd=d,timeout=360)
        row[s+"_s"]=time.perf_counter()-t
        row[s+"_code"]=p.returncode
        (d/"native.json").write_text(json.dumps(row,indent=2))
    if task=="reopen":
        p=Path(file).resolve(strict=True)
        row["original"]=p.name;row["sha256"]=digest(p)
        invoke("reopen",["comsolbatch.exe","-np","1","-inputfile",str(p),"-outputfile","readback.mph","-norun"])
        r=parts(p)
        row.update(parts=r,same=bool(r) and r==parts(d/"readback.mph"))
        if not row["same"]:raise RuntimeError("solution bytes mismatch")
    else:
        src=task+".java"
        (d/src).write_bytes((HERE/src).read_bytes())
        invoke("compile",["comsolcompile.exe",src])
        if not (d/(task+".class")).exists():raise RuntimeError("see compile.log")
        invoke("batch",["comsolbatch.exe","-np","1","-inputfile",task+".class","-outputfile","case.mph"])
        lines=(d/"batch.log").read_bytes().decode("gb18030","replace").splitlines()
        row["output"]=[line for line in lines if line.startswith(("CHECK ","ADJ "))]
        row["complete"]=any(line.startswith("CHECK tip_m" if task=="Probe" else "ADJ END ") for line in row["output"])
    print(json.dumps(row,ensure_ascii=False))
    (d/"native.json").write_text(json.dumps(row,ensure_ascii=False,indent=2),encoding="utf8")
    if not row.get("complete",True):raise RuntimeError("incomplete probe: see native.json and batch.log")

if __name__=="__main__":main(*sys.argv[1:])
