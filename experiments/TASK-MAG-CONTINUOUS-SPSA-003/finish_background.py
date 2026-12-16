"""Companion for one running stagger.py full. No training, tuning or retries."""
import sys,time,json,subprocess,shutil,traceback
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from pilot import HERE,load,save,must
from solve import digest

out=HERE/"results"
local=HERE/"local"
start=time.monotonic()
def stamp(label):
    msg=dict(time=time.strftime("%Y-%m-%d %H:%M:%S"),stage=label)
    print(msg,flush=True)
    save(local/"background.json",msg)

def command(*args):
    print(time.strftime("%H:%M:%S"),*args,flush=True)
    subprocess.run([sys.executable,"-B","-u",*args],cwd=HERE,check=True)

def wait_for(files):
    while not all(file.is_file() and file.stat().st_size>0 for file in files):
        if time.monotonic()-start>4*3600:raise TimeoutError("formal job did not finish, check local/formal_resume.err")
        if (local/"formal_resume.err").exists() and "Traceback (most recent call last)" in (local/"formal_resume.err").read_text("utf8",errors="replace"):
            raise RuntimeError("formal job exception, see local/formal_resume.err")
        time.sleep(30)

def main():
    stamp("baseline time refinement and formal training")
    errors=[]
    def attempt(*args):
        try: command(*args)
        except Exception as exc:
            errors.append(str(exc));traceback.print_exc()
    attempt("quarter.py","B","--resume")
    stamp("waiting for locked centers")
    wait_for([out/"centers.json"])
    centers=load(out/"centers.json")
    plan=load(HERE/"protocol.json")
    hist=load(out/"history.json")
    for g in plan["methods"]:
        must(hist[g]["center"]==centers[g] and len(hist[g]["updates"])==plan["rounds"],"incomplete centers")
    frozen=digest(out/"centers.json")
    stamp("independent review and extra time refinement")
    with ThreadPoolExecutor(max_workers=2) as pool:
        a=pool.submit(attempt,"quarter.py","A","D","--resume")
        time.sleep(42)
        b=pool.submit(attempt,"quarter.py","F","N","--resume")
        a.result();b.result()
    stamp("waiting for all review and audit receipts")
    ids=[g+"_"+s for g in centers for s in ("nominal","low","high","H1","H2","H3")]
    ids.extend(g+"_"+s for g in plan["methods"] for s in ("repeat","half","mesh","long"))
    wait_for([local/k/"receipts.json" for k in ids])
    must(digest(out/"centers.json")==frozen,"centers changed")
    if not (local/"verifyA").exists():
        attempt("native.py","reopen","verifyA","local/A_nominal/case_Robot.mph")
    stamp("assembling and checking evidence")
    command("collect.py","--complete","--traces")
    attempt("verify.py","--local")
    attempt("inspect_runs.py")
    stamp("preparing figures")
    attempt("charts.py","--complete")
    attempt("progress_figure.py","results")
    attempt("figures.py","results","zero","updated")
    src=out/"figures/designs.png"
    if src.exists():shutil.copyfile(src,src.with_name("demo_designs.png"))
    attempt("figures.py","results","zero","A_nominal")
    attempt("viewer.py")
    rows=[json.loads(line) for line in (out/"evaluations.jsonl").read_text("utf8").splitlines()]
    issues=[r["id"] for r in rows if r["phase"] in ("review","audit","extra") and r["S"] is None]
    if issues:errors.append("Check failed cases "+str(issues))
    if errors:raise RuntimeError(str(errors))
    stamp("complete, awaiting manual review")

if __name__=="__main__":
    try:main()
    except BaseException as e:
        stamp("stopped: "+str(e))
        raise
