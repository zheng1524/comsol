"""Rebuild and ingest a locked JSON list. --resume only accepts bit-identical
Java source, inputs and native command version, and never reuses jobs by z."""
from concurrent.futures import ThreadPoolExecutor
from solve import *
from evaluate import ingest

def run(batch,cases,root=HERE/"local",out=HERE/"results",resume=False,cores=1):
    d=root/batch
    if d.exists():
        if not resume:raise FileExistsError(d)
        info=json.loads((d/"timing.json").read_text())
        if (json.loads((d/"input.json").read_text())!=cases or (d/"Crawl.java").read_text("ascii")!=generate(cases)
            or info["source_sha256"]!=digest(d/"Crawl.java") or info["model_sha256"]!=digest(HERE/"Crawl.java.in")
            or info["cores"]!=cores or "batch_exit" not in info):
            raise ValueError("incomplete job or fingerprint mismatch: "+batch)
        if (d/"batch.log").exists():
            with (d/"batch.log").open("rb") as stream:
                if b"6.1.0.252" not in stream.read(4096):raise ValueError("COMSOL revision mismatch")
        if (d/"receipts.json").exists():
            receipt=json.loads((d/"receipts.json").read_text())
            if receipt["reader"]!=digest(HERE/"evaluate.py") or receipt["ledger"]!=digest(d/"records.json"):
                raise ValueError("reader/record revision mismatch: "+batch)
            records=json.loads((d/"records.json").read_text())
            for r in records:
                if "raw_sha256" in r and digest(out/"raw"/(r["id"]+".npz"))!=r["raw_sha256"]:
                    raise ValueError("raw data revision mismatch")
            return records
    else:
        execute(batch,cases,root,cores)
    records=ingest(d,out)
    (d/"receipts.json").write_text(json.dumps(dict(reader=digest(HERE/"evaluate.py"),
        ledger=digest(d/"records.json"))))
    return records

def parallel(jobs,workers=3,**opts):
    with ThreadPoolExecutor(max_workers=workers) as pool:
        fut=[pool.submit(run,b,cases,**opts) for b,cases in jobs.items()]
        return [r for f in fut for r in f.result()]

if __name__=="__main__":
    import argparse
    a=argparse.ArgumentParser()
    a.add_argument("jobs",type=Path)
    a.add_argument("--resume",action="store_true")
    a.add_argument("--workers",type=int,default=3)
    a.add_argument("--folder",type=Path,default=HERE)
    args=a.parse_args()
    parallel(json.loads(args.jobs.read_text("utf8")),args.workers,root=args.folder/"local",
             out=args.folder/"results",resume=args.resume)
