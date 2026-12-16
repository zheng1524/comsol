"""Quick validation of the frozen record; no optimization or file writes with --quick."""
import argparse
import json
import hashlib
from pathlib import Path
from PIL import Image
import numpy as np
from diagnose import basics
from review import ROOT,DATA,REVIEW,runs,dump,idof,START,csvout
from fields import decode
from solid import simulate,C
from search import SPEC

def read(p):
    return json.loads(p.read_text(encoding="utf8"))

def lines(p):
    return list(map(json.loads,p.read_text().splitlines()))

def validate():
    basics()
    for name,folder,letter in [("selected","print","A"),("reserve","reserve","B")]:
        base = ROOT/"output"/folder
        r = read(DATA/(name+".json"))
        a,v = decode(r["genome"])
        assert v==read(base/"reference.json")|dict(geometry="ok",genome=r["genome"])
        digest = r["design_sha"]
        assert digest==v["design_sha"]
        parent = base/digest[:16]
        m = read(parent/"manifest.json")
        assert m["size_mm"]==[24,6,3] and m["body_mm3"]==270
        assert m["source_record_sha256"]==hashlib.sha256((DATA/(name+".json")).read_bytes()).hexdigest()
        assert m["source_config_sha256"]==hashlib.sha256((ROOT/"config.json").read_bytes()).hexdigest()
        for path,sha in m["sha256"].items():
            assert hashlib.sha256((parent/path).read_bytes()).hexdigest()==sha
        for obj in ("fit_coupon","open_mold"):
            assert hashlib.sha256((base/(obj+".stl")).read_bytes()).hexdigest()==read(base/"tooling_check.json")[obj]["sha256"]
        assert (ROOT/"output"/"pdf"/f"MAG003_{letter}_A4.pdf").read_bytes().startswith(b"%PDF")
        assert all(t["matched_source_cells_each_layer"] and t["layers"]==15 for t in read(parent/"slices.json")["stls"].values())
    rows = [r for _,_,batch in runs() for r in batch]
    for r in rows:
        valid = len(r["runs"])==2 and all(t["status"]=="ok" for t in r["runs"])
        assert r["score"]==(min(t["mean_mm"] for t in r["runs"]) if valid else None)
    for e in ("ref","low"):
        with Image.open(ROOT/"figures"/f"motion_{e}.gif") as im:
            assert im.n_frames==97
    assert len(rows)==1152 and sum(r["forwards"] for r in rows)==1292
    print("Verified",len(rows),"entries and output files",SPEC)
    return rows

def control():
    from diagnose import jobs
    a,r = decode(read(DATA/"reserve.json")["genome"])
    path = REVIEW/"B_control.jsonl"
    if not path.exists():
        with path.open("w") as f:
            for name,kw in [("free",dict(mu=0.)),("off",dict(amp=0.))]:
                t = simulate(a,div=2,**kw)
                print(json.dumps(dict(digest=idof(r),test=name,**t)),file=f,flush=True)
    # Preserve the original 4-cycle observation and threshold. Is the drift sustained?
    free,off = lines(path)
    assert free["com_range_mm"]<1e-8
    print("4-cycle reference off drift under 0.001 mm?",abs(off["mean_mm"])<.001)
    queue = [(idof(r),a,e,test,dict(div=2,**kw)) for e in ("ref","low")
             for test,kw in [("off20",dict(amp=0.,cycles=20)),("warm10",dict(warm=10))]]
    jobs(queue,"review/settling.jsonl",threads=4)
    for z in lines(REVIEW/"settling.jsonl"):
        if z["test"]=="off20":
            print(z["env"],"first and last four",np.mean(z["step_mm"][:4]),np.mean(z["step_mm"][-4:]))
            assert abs(np.mean(z["step_mm"][-4:]))<.001

def account(rows):
    sources = {}
    for p in sorted(DATA.glob("*.jsonl"))+sorted(REVIEW.glob("*.jsonl")):
        source = lines(p)
        if p.name=="panel.jsonl":
            source = [t for r in source for t in r.get("runs",[])]
        sources[p.stem] = source
    sources["search"] = [t for r in rows if not r["hit"] for t in r["runs"]]
    counts = {k:dict(forwards=len(v),steps=sum(r["steps"] for r in v),call_s=sum(r["wall_s"] for r in v)) for k,v in sources.items()}
    total = {k:sum(r[k] for r in counts.values()) for k in ("forwards","steps","call_s")}
    elapsed = [float(l.split()[-1]) for l in (DATA/"search_time.txt").read_text().splitlines()
               if l.startswith("done ")]
    dump(DATA/"cost.json",dict(total=total,by_phase=counts,formal_elapsed_s=elapsed[-1] if elapsed else None))
    print(total)
    audit = []
    for name,source in sources.items():
        if name=="search": continue
        for t in source:
            audit.append(dict(source=name,case=t.get("case",t.get("digest",t.get("legacy",""))),test=t.get("test",""),
                mu=t.get("mu"),law=t.get("law","F"),dt_s=t["dt_s"],div=t.get("div",t.get("refine")),
                status=t["status"],cycles=t["cycles"],mean_mm=t.get("mean_mm"),step_mm=t.get("step_mm"),
                wall_s=t["wall_s"],steps=t["steps"]))
    csvout(DATA/"nonsearch.csv",audit)

if __name__=="__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--quick",action="store_true")
    parser.add_argument("--control",action="store_true")
    args = parser.parse_args()
    rows = validate()
    if args.control: control()
    if not args.quick: account(rows)
