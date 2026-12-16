"""One independent reproduction from the portable input ledger. No training state."""
import argparse
from pathlib import Path
import json
from solve import DEFAULT,HERE,case
from batch import run

if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("id");p.add_argument("--folder",type=Path,required=True)
    p.add_argument("--resume",action="store_true")
    args=p.parse_args()
    records=[json.loads(line) for line in (HERE/"results"/"evaluations.jsonl").read_text(encoding="utf8").splitlines()]
    r=next(r for r in records if r["id"]==args.id)
    if r["status"]=="geometry_rejected":raise ValueError("no submitted geometry")
    conf=case(r["id"],r["z"],r["xi"],**{k:r[k] for k in DEFAULT})
    root=args.folder.resolve()
    values=run(r["id"],[conf],root=root/"local",out=root/"results",resume=args.resume)
    if values[0]["S"] is not None and r["S"] is not None:
        print("independent change in mm/cycle",values[0]["S"]-r["S"])
    if "raw_sha256" not in values[0]:raise SystemExit(1)
