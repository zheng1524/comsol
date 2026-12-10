"""Rebuild fair search curves, signed cross-evaluations and experiment accounting."""
import argparse
import csv
import json
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
from design import decode,SEED
from finalists import best_rows
from render import COLORS
from summarize import collect


def write_csv(path,rows):
    if rows:
        with path.open("w",newline="",encoding="utf-8-sig") as f:
            writer=csv.DictWriter(f,list(dict.fromkeys(k for row in rows for k in row)),lineterminator="\n")
            writer.writeheader()
            writer.writerows(rows)


def analyze(folder):
    search=folder/"search"
    review=folder/"review"
    manifest=json.loads((review/"manifest.json").read_text())
    cross=[]
    for selected,cases in manifest.items():
        for test,tag in cases.items():
            r=json.loads((review/(tag+".json")).read_text())
            cross.append(dict(selected=selected,test=test,env=r["env"],hash=r["design_sha"],status=r["status"],
                         max_module_strain=r.get("peak_module_strain"),signed_mm=r.get("mean_mm"),
                         cumulative_mm=r.get("cumulative_mm"),steps_mm=json.dumps(r.get("step_mm"))))
    write_csv(folder/"cross.csv",cross)
    groups=[]
    all_rows=[]
    for path in sorted(search.glob("*.jsonl")):
        rows=[json.loads(line) for line in path.read_text().splitlines()]
        best=None
        points=[]
        for r in rows:
            if r["status"]=="ok" and (best is None or r["mean_mm"]>best["mean_mm"]):
                best=r
            points.append(np.nan if best is None else best["mean_mm"])
        all_rows.extend(rows)
        groups.append((path.stem,rows,best,points))
    envs=sorted({rows[0]["env"] for _,rows,_,_ in groups},reverse=True)
    fig,axes=plt.subplots(len(envs),2,squeeze=False,figsize=(8,3.4*len(envs)),layout="constrained")
    search_summary=[]
    for name,rows,best,points in groups:
        env=rows[0]["env"]
        axes_row=axes[envs.index(env)]
        for ax,x,title in zip(axes_row,[np.arange(1,len(rows)+1),[r["elapsed_s"]/60 for r in rows]],
                              ["Submitted candidates","Wall time per group (min)"]):
            group=rows[0]["strategy"]
            offset="CDPF".index(group)
            ax.step(x,points,where="post",label=group,alpha=0.78,lw=1.3,
                    color=("#2878a3","#c46613","#45914d","#8b4c91")[offset],
                    marker=("o","s","^","x")[offset],ms=4,markevery=(offset,5))
            ax.set(xlabel=title,ylabel="Best feasible stride (mm/cycle)",title=env+" friction")
            ax.legend()
        hit=next((r for r in rows if r["status"]=="ok" and r["mean_mm"]>=0.05),None)
        search_summary.append(dict(group=name,n=len(rows),forwards=sum(r["forwards"] for r in rows),
            feasible=sum(r["status"]=="ok" for r in rows),wall_s=rows[-1]["elapsed_s"],
            best_mm=best and best["mean_mm"],best_hash=best and best["design_sha"],
            threshold_n=hit and hit["submission"],threshold_s=hit and hit["elapsed_s"]))
    write_csv(folder/"search_summary.csv",search_summary)
    fig.savefig(folder/"curves.png",dpi=140)
    plt.close(fig)
    winners=best_rows(search)
    unique={"baseline":decode(SEED)[0]}
    hashes={manifest["baseline"]["ref"].split("-")[0]}
    if "ref_distinct" in manifest:
        tag=manifest["ref_distinct"]["ref"]
        winners["ref_distinct"]=json.loads((review/(tag+".json")).read_text())
    for key,r in winners.items():
        if r["design_sha"][:16] not in hashes:
            unique[key]=np.array(r["labels"])
            hashes.add(r["design_sha"][:16])
    fig,axs=plt.subplots(len(unique),1,figsize=(6,1.55*len(unique)),layout="constrained",squeeze=False)
    for ax,(key,lab) in zip(axs.flat,unique.items()):
        ax.imshow(lab,origin="lower",extent=(0,24,0,8),vmin=0,vmax=4,cmap=ListedColormap(COLORS),
                  interpolation="nearest")
        ax.set_title(key)
        ax.set_ylabel("y (mm)")
    axs[-1,0].set_xlabel("Reference x (mm)")
    fig.savefig(folder/"designs.png",dpi=130)
    plt.close(fig)
    collect(folder)
    cost=json.loads((folder/"cost.json").read_text())
    final=[json.loads(p.read_text()) for p in review.glob("*.json") if p.name!="manifest.json"]
    cost.update(formal_candidates=len(all_rows),formal_forwards=sum(r["forwards"] for r in all_rows),
                formal_steps=sum(r["steps"] for r in all_rows),formal_sum_call_s=sum(r["wall_s"] for r in all_rows),
                review_forwards=len(final),review_steps=sum(r["steps"] for r in final),
                review_sum_call_s=sum(r["wall_s"] for r in final))
    snapshots=[(p,r) for p in folder.glob("*.json")
               if "case" in (r:=json.loads(p.read_text(encoding="utf8")))]
    first=min(p.stat().st_mtime-r["wall_s"] for p,r in snapshots)
    last=max(p.stat().st_mtime for p in review.glob("*.json") if p.name!="manifest.json")
    cost["local_run_span_s_including_intervening_work"]=last-first
    cost["sum_forward_call_s"]=sum(cost[k] for k in ("sum_call_seconds","formal_sum_call_s","review_sum_call_s"))
    (folder/"cost.json").write_text(json.dumps(cost,indent=2),encoding="utf8")


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("folder",type=Path)
    analyze(p.parse_args().folder)
