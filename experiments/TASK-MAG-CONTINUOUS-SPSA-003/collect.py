"""Collect lightweight evidence without starting COMSOL. Never ranks endpoints."""
from pathlib import Path
import json,csv,hashlib,re,sys,io,gzip
from datetime import datetime,timezone
from collections import Counter
import numpy as np
from pilot import load,HERE,must
from solve import digest
from spsa import scenarios
from geometry import audit,profiles

def write_csv(path,rows):
    if not rows:return
    fields=list(dict.fromkeys(k for r in rows for k in r))
    with path.open("w",encoding="utf8",newline="") as f:
        s=csv.DictWriter(f,fieldnames=fields,lineterminator="\n")
        s.writeheader()
        for row in rows:s.writerow({k:json.dumps(v,ensure_ascii=False,separators=(",",":")) if isinstance(v,(list,dict)) else v for k,v in row.items()})

def precheck(root,complete=False,partial=False):
    logs=sorted((root/"local").glob("*/records.json"))
    must(logs,"No local solver records. Use verify.py to check a portable checkout.")
    keys=[r["id"] for path in logs for r in load(path)]
    out=root/"results"
    if not partial and (out/"evaluations.jsonl").exists():
        observed={json.loads(s)["id"] for s in (out/"evaluations.jsonl").read_text("utf8").splitlines()
                  if json.loads(s)["status"]!="geometry_rejected"}
        must(observed<=set(keys),"Refused to overwrite a larger archive. Use a fresh checkout or output folder.")
    if complete:
        plan=load(HERE/"protocol.json")
        hist=load(out/"history.json")
        centers=load(out/"centers.json")
        expected={"repeat","half","mesh","long","zero","off","free","strip","slider","updated",
                  "pre_plus","pre_minus","pre_plus_half","pre_minus_half","sampling","penalty","stiff"}
        for g in plan["methods"]:
            must(len(hist[g]["updates"])==plan["rounds"] and hist[g]["center"]==centers[g],"training incomplete")
            for u in hist[g]["updates"]:
                if u["reason"]!="geometry_rejected":
                    expected.update(f"{g}{u['t']:02}_{s}" for s in ("plus","minus"))
            expected.update(g+"_"+s for s in ["repeat","half","mesh","long"])
        expected.update(g+"_"+e for g in centers for e in (scenarios()["common"]|scenarios()["holdout"]))
        must(expected<=set(keys),"Incomplete archive, missing "+str(sorted(expected-set(keys))))
    return logs

def evidence(root,logs):
    out=root/"results"
    data={}; costs=[]; artifacts=[]; stepinfo=[]
    interrupted={r["id"]:r for r in load(out/"interruption.json")} if (out/"interruption.json").exists() else {}
    for p in logs:
        d=p.parent
        rows=load(p);info=load(d/"timing.json")
        if "wall_s" not in info:continue
        for file in d.glob("*.mph"):
            artifacts.append(dict(id=rows[-1]["id"],path=file.relative_to(root).as_posix(),
                bytes=file.stat().st_size,sha256=digest(file)))
        orig=d/"timing.original.json"
        end=(d/("records.json" if orig.exists() else "timing.json")).stat().st_mtime
        if info.get("estimated_from_file_times"):
            end=datetime.fromisoformat(interrupted[d.name]["stop"]).timestamp()
        begin=end-info["wall_s"]
        log=d/"batch.log"
        full=log.read_bytes() if log.exists() else b""
        chunks={c.splitlines()[0].decode().strip():c for c in full.split(b"S3 BEGIN ")[1:]}
        tail=full[-4096:].decode("gb18030","replace")
        save_match=re.search(r"保存时间\s*[:：]\s*([0-9.]+)\s*s",tail)
        log_hash=hashlib.sha256(full).hexdigest() if full else digest(d/"compile.log")
        for i,r in enumerate(rows):
            key=r["id"];must(key not in data,"duplicate ID")
            r["log"]=(d/("batch.log" if log.exists() else "compile.log")).relative_to(root).as_posix()
            r.setdefault("group","B" if key=="zero" else "preflight")
            r.setdefault("env_id","nominal" if r["xi"]==[.35,1,1,1] and r["mode"]=="robot" else key)
            r.setdefault("side","control");r.setdefault("t",0);r.setdefault("seed",None)
            r.setdefault("active",[]);r.setdefault("probe",[]);r.setdefault("c",0.)
            r.setdefault("delta",[0]*9)
            r["phase"]=("train" if re.fullmatch(r"[AFDN]\d\d_(plus|minus)",key)
                else r["side"] if r["side"] in ("review","audit","extra") else "preflight")
            sig=json.dumps([r["mode"],r["A"],r["z"]],separators=(",",":"))
            r["design_sha256"]=hashlib.sha256(sig.encode()).hexdigest()
            r["cache_hit"]=False;r["retries"]=0
            r["batch_wall_s"]=info["wall_s"]
            r["log_sha256"]=log_hash
            if r["mode"]=="robot":
                r["continuous"]=audit(r["z"],r["A"])
                v=r.get("material",{})
                if v:
                    q=np.linspace(0,24,4097)
                    a=np.unique(np.load(out/"raw"/(key+".npz"))["xy"][0,:,0])
                    r["profile_error_sample_mm"]=float(max(np.max(abs(np.interp(q,a,y)-y0))
                        for y,y0 in zip(profiles(r["z"],a)[:4],profiles(r["z"],q)[:4])))
            block=chunks.get(key,b"")
            lines=re.findall(rb"(?m)^ *([0-9]+) +([0-9.eE+-]+) +([0-9.eE+-]+) +[0-9]+ +[0-9]+ +[0-9]+ +[0-9]+ +[-0-9]+ +([0-9]+) ",block)
            if lines:
                steps=[float(l[2]) for l in lines if float(l[2])>0]
                r.update(internal_steps=int(lines[-1][0]),dt_min_s=min(steps),dt_max_s=max(steps),nl_rejections=int(lines[-1][3]))
            if not r["solve_attempt"] or r["status"] in ("numerical_failure","read_error"):
                errors=[line.decode("gb18030","replace")[:300] for line in block.splitlines() if line.startswith(b"S3 FAIL ")]
                if not log.exists() and b"Unable to create lock manager" in (d/"compile.log").read_bytes():
                    errors=["Equinox: Unable to create lock manager. No forward solve."]
                    r["failure_stage"]="compiler_startup"
                if interrupted.get(key,{}).get("log_sha256")==log_hash:
                    r["failure_stage"]="session_interruption"
                    errors=["Session interrupted before endpoint. No score. Timing estimated from files." if
                            info.get("estimated_from_file_times") else "Session interrupted before endpoint. No score."]
                r["failure_detail"]=errors or {"compile":info.get("compile_exit"),"batch":info.get("batch_exit"),"class":(d/"Crawl.class").exists()}
            if "raw_sha256" in r:
                r["raw"]="results/raw/"+key+".npz"
                must(digest(root/r["raw"])==r["raw_sha256"],"changed raw "+key)
            data[key]=r
            for j,s in enumerate(r.get("steps_mm",[])):
                stepinfo.append(dict(id=key,cycle=j+1,step_mm=s,recoil_mm=r["recoil_mm"][j],arch_amplitude_mm=r["arch_amp_mm"][j],
                    front_min=r["front_min"][j],front_max=r["front_max"][j],rear_Ns=r["impulse_Ns"][j][0],front_Ns=r["impulse_Ns"][j][1]))
        costs.append(dict(batch=d.name,ids=[r["id"] for r in rows],phase=rows[-1]["phase"],group=rows[-1]["group"],
            begin=datetime.fromtimestamp(begin).isoformat(timespec="seconds"),end=datetime.fromtimestamp(end).isoformat(timespec="seconds"),
            slots=len(rows),forwards=sum(r["solve_attempt"] for r in rows),converged=sum("solve_s" in r for r in rows),
            readable=sum("raw" in r for r in rows),physical_fail=sum(r["status"]=="physical_failure" for r in rows),
            geometry_s=info["geometry_s"],compile_s=info["compile_s"],batch_s=info.get("batch_s"),
            mesh_s=sum(r.get("mesh_s",0) for r in rows),setup_incl_mesh_s=sum(r.get("setup_s",0) for r in rows),
            integrate_s=sum(r.get("solve_s",0) for r in rows),read_s=sum(r.get("read_s",0) for r in rows),
            save_s_cli=float(save_match[1]) if save_match else None,
            wall_s=info["wall_s"],compile_exit=info["compile_exit"],batch_exit=info.get("batch_exit"),cores=info["cores"]))
    updates=[]
    if (out/"demo.json").exists():updates.append({"phase":"demo",**load(out/"demo.json")["update"]})
    if (out/"history.json").exists():
        for g,state in load(out/"history.json").items():
            for u in state["updates"]:
                updates.append({"phase":"train",**u})
                if u["reason"]=="geometry_rejected":
                    for side in ["plus","minus"]:
                        key=f"{g}{u['t']:02}_{side}"
                        data[key]=dict(id=key,phase="train",group=g,side=side,status="geometry_rejected",solve_attempt=0,
                                  S=None,Q=None,**{k:u[k] for k in ["seed","t","xi","env_id","active","probe","c","delta","z"]})
    def native_summary():
        extra=[]
        for name in ("probe2","reopen","verifyZero","verifyA","verifyN","adj1","adj2","bdf1","bdf2","bdf3","split1","split2","split3"):
            d=root/"local"/name
            if not d.exists():continue
            for p in d.glob("*.mph"):
                artifacts.append(dict(id=name,path=p.relative_to(root).as_posix(),bytes=p.stat().st_size,sha256=digest(p)))
            for filename in ("verification.json","native.json","diagnostic.json"):
                if (d/filename).exists():
                    extra.append(dict(id=name,record=filename,values=load(d/filename)))
            p=d/"batch.log"
            if p.exists():
                logs=p.read_bytes().decode("utf8" if name=="probe2" else "gb18030","replace").splitlines()
                keep=[s for s in logs if s.startswith(("CHECK ","ADJ ","BDF ","使用伴随法","总时间","保存时间","伴随解失败","初始值","错误信息"))]
                extra.append(dict(id=name,record="native_log_excerpt",lines=keep))
        dev=root/"local"/"checks"/"timing.json"
        if dev.exists():extra.append(dict(id="checks",record="generic_syntax_compiler_error",values=load(dev)))
        (out/"diagnostics.json").write_text(json.dumps(extra,indent=2,ensure_ascii=False)+"\n",encoding="utf8",newline="\n")
    native_summary()
    write_csv(out/"updates.csv",updates)
    write_csv(out/"cost.csv",costs)
    write_csv(out/"cycles.csv",stepinfo)
    write_csv(out/"models.csv",artifacts)
    (out/"evaluations.jsonl").write_text("".join(json.dumps(r,ensure_ascii=False,allow_nan=False,separators=(",",":"))+"\n"
                    for r in data.values()),encoding="utf8",newline="\n")
    print(len(data),"slots",Counter(r["status"] for r in data.values()))
    return data

def reviews(out,data):
    groups=["B",*load(HERE/"protocol.json")["methods"]]
    audits=[];cross=[];summary=[]
    dims={}
    for g in groups:
        main=data[g+"_nominal"]
        base=main["S"]
        diff=[]
        for s in ("repeat","half","mesh","long"):
            r=data[s if g=="B" else g+"_"+s]
            ds=None if base is None or r["S"] is None else r["S"]-base
            if ds is not None:diff.append(abs(ds))
            audits.append(dict(group=g,check=s,id=r["id"],nominal_S=base,S=r["S"],diff=ds,status=r["status"],
                            step_mm=r.get("steps_mm"),solve_s=r.get("solve_s")))
        dims[g]=max(diff) if len(diff)==4 else None
    for split in ("common","holdout"):
        for env,xi in scenarios()[split].items():
            b=data["B_"+env]
            for g in groups:
                r=data[g+"_"+env]
                must(r["xi"]==xi and r["z"]==load(out/"centers.json")[g],"bad review")
                both=b["status"]==r["status"]=="stable"
                delta=None if b["S"] is None or r["S"] is None else r["S"]-b["S"]
                cross.append(dict(split=split,env=env,group=g,id=r["id"],xi=xi,status=r["status"],S=r["S"],
                    difference_B=delta,both_stable=both,stable_diff=delta if both else None,delta_num_nominal=dims[g],
                    steps=r.get("steps_mm"),spread_mm=r.get("spread_mm"),switches=r.get("support_cycles"),
                    max_penetration_mm=r.get("max_penetration_mm"),solve_s=r.get("solve_s"),wall_s=r.get("batch_wall_s")))
        for g in groups:
            rows=[r for r in cross if r["group"]==g and r["split"]==split]
            statuses=Counter(r["status"] for r in rows)
            summary.append(dict(group=g,split=split,n=len(rows),stable=statuses["stable"],slow_or_unstable=statuses["slow_or_unstable"],
                    physical_failure=statuses["physical_failure"],numerical_or_read_failure=sum(r["S"] is None for r in rows),
                    both_stable=sum(r["both_stable"] for r in rows),paired_diff=[r["stable_diff"] for r in rows]))
    write_csv(out/"cross.csv",cross);write_csv(out/"summary.csv",summary);write_csv(out/"resolution.csv",audits)
    extra=[]
    for g in groups:
        if g+"_quarter" not in data:continue
        keys=[g+"_nominal","half" if g=="B" else g+"_half",g+"_quarter"]
        for dt,k in zip([1,.5,.25],keys):
            item=data[k]
            extra.append(dict(group=g,id=k,dt_ms=dt,S=item["S"],status=item["status"],steps=item.get("steps_mm"),
                              solve_s=item.get("solve_s"),wall_s=item.get("batch_wall_s")))
    write_csv(out/"time_refinement.csv",extra)

def traces(out,data):
    # Compact archive of the solver's actual outputs, independent of the full node archive.
    with gzip.GzipFile(filename=str(out/"traces.csv.gz"),mode="wb",mtime=0) as f:
        f.write(b"id,t_s,com_x_mm,com_y_mm,normal_rear_N,normal_front_N,arch_mm,vx_m_s,vy_m_s,friction_N,friction_power_W,battery_x_mm,battery_y_mm,battery_deg,pcb_x_mm,pcb_y_mm,pcb_deg\n")
        for name,r in data.items():
            if "raw" not in r or r["mode"]!="robot":continue
            with np.load(out/"raw"/(name+".npz")) as z:
                d=z["data"];v=d[:,4:6]/d[:,1:2]
                mat=np.c_[z["t"],z["com"],z["normal"],z["arch"],v,d[:,25:27]*.003,*z["pose"]]
                np.savetxt(f,mat,delimiter=",",fmt=name+","+",".join(["%.14g"]*mat.shape[1]))

if __name__=="__main__":
    import argparse
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--folder",type=Path,default=HERE)
    p.add_argument("--complete",action="store_true")
    p.add_argument("--traces",action="store_true")
    opt=p.parse_args()
    root=opt.folder.resolve();out=root/"results"
    logs=precheck(root,opt.complete)
    data=evidence(root,logs)
    if opt.complete:reviews(out,data)
    if opt.traces:traces(out,data)
