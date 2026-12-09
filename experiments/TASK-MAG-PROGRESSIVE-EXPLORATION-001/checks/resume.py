"""Replay a completed progressive run and proof-test the JSONL recovery path."""
import json
import sys
import tempfile
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"src"))
from compare import ROOT, CONFIG, run_one

if __name__=="__main__":
    origin=ROOT/"results/main"
    plan=json.loads((origin/"manifest.json").read_text())["plan"]
    name="progressive-11.jsonl"
    authoritative=(origin/name).read_bytes().splitlines(keepends=True)
    expected=[json.loads(s) for s in authoritative]
    def measured(r):
        return {k:v for k,v in r.items() if k not in ("solve_s","optimizer_s","wall_s")}
    with tempfile.TemporaryDirectory(dir=ROOT/"results") as temp:
        folder=Path(temp)
        fresh=run_one(folder,"progressive",11,plan,CONFIG)
        assert [measured(r) for r in fresh]==[measured(r) for r in expected]
        # Simulate a killed writer during the last 4-D row, before the second transition.
        (folder/name).write_bytes(b"".join(authoritative[:99])+authoritative[99][:19])
        resumed=run_one(folder,"progressive",11,plan,CONFIG)
        assert [measured(r) for r in resumed]==[measured(r) for r in expected]
    proof=dict(run=name,designs=len(expected),identical_except=["solve_s","optimizer_s","wall_s"],
               replay_exact=True,resume_from_complete_rows=99,partial_bytes=19,resume_exact=True)
    (ROOT/"results/replay.json").write_text(json.dumps(proof,indent=2))
    print(proof)
