"""Once-only recovery of the interrupted 2026-12-16 training archive.

Keep an immutable local copy of every affected directory before this step.
Never synthesise a solver exit status or a score. Run only while idle.
"""
from pathlib import Path
from datetime import datetime
import json
from pilot import load,must,HERE,fingerprint
from solve import generate,digest
from batch import run
from resume import normalize

stopped=["A08_plus","A08_minus","F08_plus","F08_minus","N07_plus","N07_minus"]

def main():
    root=HERE/"local";out=HERE/"results"
    must(load(out/"lock.json")["files"]==fingerprint(),"source differs")
    saved=root/"interruption"
    meta=[]
    for name in stopped+["B_quarter","D08_plus"]:
        old=saved/name
        must(old.is_dir(),"missing interruption snapshot "+name)
        conf=load(old/"input.json")
        info={"id":name,"input_sha256":digest(old/"input.json")}
        if name=="D08_plus":
            must([f.name for f in old.iterdir()]==["input.json"],"more than queued input")
            meta.append(info|{"stage":"queued_only"});continue
        log=(old/"batch.log").read_bytes()
        timing=load(old/"timing.json")
        must((old/"Crawl.java").read_text("ascii")==generate(conf) and
             digest(old/"Crawl.java")==timing["source_sha256"],"source mismatch "+name)
        must(b"S3 BEGIN " in log and b"S3 DONE " not in log and b"S3 SOLVED " not in log
             and not (out/"raw"/(name+".npz")).exists(),"not an interrupted job "+name)
        end=(saved/"F08_minus"/"timing.json").stat().st_mtime
        estimated=end-(old/"input.json").stat().st_mtime
        info.update(timing_original=timing,stage="integrating" if b"S3 START " in log else "starting",
                    log_sha256=digest(old/"batch.log"),wall_estimate_s=estimated,
                    stop=datetime.fromtimestamp(end).isoformat(timespec="seconds"))
        meta.append(info)
        if name=="B_quarter":continue
        d=root/name
        must(digest(d/"batch.log")==info["log_sha256"] and digest(d/"input.json")==info["input_sha256"],"different job")
        if "batch_exit" not in timing:
            must(name=="N07_plus" and estimated>timing["wall_s"],"unexpected incomplete timing")
            timing.update(batch_exit=None,batch_s=estimated-timing["wall_s"],wall_s=estimated,
                          estimated_from_file_times=True)
            (d/"timing.json").write_text(json.dumps(timing,indent=2))
        rec=run(name,conf,resume=True)[0]
        must(rec["Q"] is None and rec["S"] is None and rec["status"]=="numerical_failure","invalid score")
    normalize()
    (out/"interruption.json").write_text(json.dumps(meta,indent=2)+"\n",newline="\n")

if __name__=="__main__":main()
