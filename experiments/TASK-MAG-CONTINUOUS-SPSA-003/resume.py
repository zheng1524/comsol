"""Normalize only terminal compiler timeouts for the frozen --resume validator."""
from pathlib import Path
import json,sys,subprocess
from solve import HERE,digest

def normalize(root=HERE):
    for complete in (root/"local").glob("*/receipts.json"):
        d=complete.parent
        t=d/"timing.json"
        row=json.loads(t.read_text())
        if "batch_exit" in row:continue
        if not (row["compile_exit"]==-1 and not (d/"Crawl.class").exists() and
                not (d/"batch.log").exists() and b"Unable to create lock manager" in (d/"compile.log").read_bytes()
                and digest(d/"records.json")==json.loads(complete.read_text())["ledger"]
                and all(not r["solve_attempt"] and r["S"] is None and r["Q"] is None
                        for r in json.loads((d/"records.json").read_text()))):
            raise RuntimeError("not a verified compiler lock timeout "+str(d))
        backup=d/"timing.original.json"
        with backup.open("xb") as f:f.write(t.read_bytes())
        row["batch_exit"]=None
        t.write_text(json.dumps(row,indent=2))
        print("recorded no batch",d.name)

if __name__=="__main__":
    import argparse
    opt=argparse.ArgumentParser(add_help=False)
    opt.add_argument("--folder",type=Path,default=HERE)
    namespace,_=opt.parse_known_args()
    normalize(namespace.folder.resolve())
    if sys.argv[1:]:
        raise SystemExit(subprocess.call([sys.executable,str(HERE/"pilot.py"),*sys.argv[1:],"--resume"]))
