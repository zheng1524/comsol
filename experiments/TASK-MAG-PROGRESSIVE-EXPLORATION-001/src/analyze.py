"""Produce figures, summary tables and independent refined-mesh replay of finalists."""
import csv
import json
from collections import Counter
from statistics import median
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from beam import CONFIG, ROOT, evaluate
from compare import STRATEGIES

LABELS=["固定 2 维","直接 8 维","渐进 2→4→8 维","Sobol 8 维"]
COLORS=["#6a696a","#1d6486","#cc581f","#5a7954"]
plt.rcParams.update({"font.sans-serif":["Microsoft YaHei","DejaVu Sans"],"axes.unicode_minus":False,
                     "axes.spines.top":False,"axes.spines.right":False,"font.size":9,"savefig.dpi":160})


def csvfile(path,rows):
    with path.open("w",newline="",encoding="utf-8-sig") as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)


def load_runs(group):
    folder=ROOT/"results"/group
    manifest=json.loads((folder/"manifest.json").read_text())
    runs={}
    for path in sorted(folder.glob("*.jsonl")):
        rows=[json.loads(l) for l in path.read_text().splitlines()]
        assert [r["i"] for r in rows]==list(range(1,sum(manifest["plan"]["quotas"])+1))
        assert rows[0]["feasible"] and max(abs(r["volume"]-1.44e-7) for r in rows)<1e-18
        assert all(len(r["loads"])==r["internal_solves"] for r in rows)
        runs[(rows[0]["strategy"],rows[0]["seed"])]=rows
    assert len(runs)==len(manifest["plan"]["seeds"])*4
    return runs,manifest


def best_of(rows):
    return max((r for r in rows if r["feasible"]), key=lambda r:r["J"])


def summarize(group,runs,manifest):
    result=[]
    for (strategy,seed),rows in runs.items():
        best=best_of(rows)
        status=Counter(r["status"] for r in rows)
        record=dict(group=group,strategy=strategy,seed=seed,N=len(rows),best=best["J"],best_i=best["i"],
                    feasible=status["ok"],mechanical=status["mechanical"],numerical=status["numerical"],geometry=status["geometry"],
                    evals=sum(r["physics_evaluations"] for r in rows),internal_solves=sum(r["internal_solves"] for r in rows),
                    retries=sum(r["retries"] for r in rows),pool_candidates=sum(r["pool_candidates"] for r in rows),
                    duplicate_rejections=sum(r["duplicate_rejections"] for r in rows),
                    solve_s=sum(r["solve_s"] for r in rows),optimizer_s=sum(r["optimizer_s"] for r in rows),
                    wall_s=rows[-1]["wall_s"],residual_max=max(s["residual"] for r in rows for s in r["loads"]))
        for target in [.455,.47]:
            hit=next((r for r in rows if r["feasible"] and r["J"]>=target),None)
            record["i_"+str(target)]=hit["i"] if hit else None
            record["s_"+str(target)]=hit["wall_s"] if hit else None
        if group=="main":
            fine=evaluate(best["x"],dict(manifest["config"],N=384))
            record.update(fine_J=fine["J"],fine_sag=fine["sag"],fine_feasible=fine["feasible"],
                          coarse_sag=best["sag"],d_mm=best["d"]*1000,coarse_strain=best["strain"])
        result.append(record)
    csvfile(ROOT/f"results/{group}/summary.csv",result)
    return result


def charts(runs,summary,group):
    fig,ax=plt.subplots(1,2,figsize=(10,3.7),layout="constrained")
    for st,label,color in zip(STRATEGIES,LABELS,COLORS):
        group_rows=[rs for (s,_),rs in runs.items() if s==st]
        B=np.array([np.maximum.accumulate([r["J"] if r["feasible"] else -np.inf for r in rs]) for rs in group_rows])
        times=np.array([[r["wall_s"] for r in rs] for rs in group_rows])
        # Median and min-max over common observed time; previous-best step held until next evaluation.
        t=np.linspace(times[:,0].max(),times[:,-1].min(),250)
        V=np.array([b[np.searchsorted(tm,t,side="right")-1] for b,tm in zip(B,times)])
        for a,x,y in [(ax[0],np.arange(1,B.shape[1]+1),B),(ax[1],t,V)]:
            a.fill_between(x,y.min(axis=0),y.max(axis=0),color=color,alpha=.09,step="post")
            a.step(x,np.median(y,axis=0),where="post",color=color,label=label,lw=1.6)
    for a,xlab in zip(ax,["已提交的设计评价次数","运行内实测墙钟时间 (s)"]):
        a.grid(axis="y",alpha=.23)
        a.set(xlabel=xlab,ylabel="最佳可行端高 / 梁长")
    ax[0].legend(fontsize=8)
    fig.suptitle({"main":"主对照","small":"小预算对照","tight":"收紧下垂约束"}[group]+"  ·  中位数与种子全距")
    fig.savefig(ROOT/f"figures/{group}_curves.png")
    plt.close(fig)
    if group!="main":
        return
    fig,ax=plt.subplots(1,2,figsize=(9.4,3.8),layout="constrained")
    for idx,(st,label,color) in enumerate(zip(STRATEGIES,LABELS,COLORS)):
        subset=[r for r in summary if r["strategy"]==st]
        vals=np.array([r["best"] for r in subset])
        ax[0].scatter(idx+np.linspace(-.13,.13,len(subset)),vals,c=color,s=22)
        ax[0].hlines(np.median(vals),idx-.27,idx+.27,color=color,linewidth=2.5)
        solve=np.mean([r["solve_s"] for r in subset])
        opt=np.mean([r["optimizer_s"] for r in subset])
        wall=np.mean([r["wall_s"] for r in subset])
        for j,(val,bottom,col,name) in enumerate([(solve,0,"#397c99","力学"),(opt,solve,"#d68047","选点与拟合"),(wall-opt-solve,solve+opt,"#b5b9b7","记录等")]):
            ax[1].bar(idx,val,bottom=bottom,color=col,label=name if idx==0 else None,width=.55)
    for a in ax:
        a.set_xticks(range(4),["固定 2 维","直接 8 维","渐进","Sobol"])
        a.grid(axis="y",alpha=.2)
    ax[0].set_ylabel("200 次后的最佳可行端高 / 梁长")
    ax[1].set_ylabel("每个种子的平均墙钟时间 (s)")
    ax[1].legend(fontsize=8)
    fig.savefig(ROOT/"figures/repeats_cost.png")
    plt.close(fig)


def shapes(runs):
    rows=runs["progressive",11]
    stages=[rows[0]]+[best_of([r for r in rows if r["stage"]==k]) for k in (2,4,8)]
    fig,axes=plt.subplots(2,4,figsize=(12.4,5.1),sharey="row",layout="constrained")
    for j,(r,label) in enumerate(zip(stages,["均匀基线","2 维阶段","4 维阶段","8 维阶段"])):
        shape=evaluate(r["x"],CONFIG,True)
        assert shape["J"]==r["J"]
        a,b=axes[:,j]
        edges=np.linspace(0,40,9)
        a.stairs(np.array(r["h"])*1e3,edges,fill=True,color="#468399",alpha=.84)
        for mod,center,col in zip(CONFIG["modules"],r["centers"],["#9a653e","#525a88"]):
            a.plot(1e3*(center+np.array([-.5,.5])*mod["length"]),[2.18,2.18],color=col,lw=5,solid_capstyle="butt")
        a.set(title=f"{label}  ·  第 {r['i']} 次",ylim=(0,2.45),xlabel="参考弧长 (mm)")
        for state,col,lbl in [("off","#777777","无场"),("on","#c35725","40 mT")]:
            xy=np.array(shape["line_"+state])*1000
            b.plot(*xy,color=col,lw=2,label=lbl)
        b.axhline(0,lw=.5,color="#a4a4a4")
        b.set_aspect("equal",adjustable="box")
        b.set(xlim=(-1,41),ylim=(-16,22),xlabel="水平位置 (mm)")
    axes[0,0].set_ylabel("骨架厚度 (mm)")
    axes[1,0].set_ylabel("中线高度 (mm)")
    axes[1,0].legend(fontsize=8)
    fig.suptitle("渐进策略，种子 11  ·  各阶段内最佳可行设计，棕色为电池，紫色为 PCB")
    fig.savefig(ROOT/"figures/stage_shapes.png")
    plt.close(fig)
    (ROOT/"results/main/stage_shapes.json").write_text(json.dumps([
        dict(i=r["i"],stage=r["stage"],x=r["x"],**evaluate(r["x"],CONFIG,True)) for r in stages],indent=2))

def main():
    output={}
    for group in ["small","main","tight"]:
        runs,manifest=load_runs(group)
        summary=summarize(group,runs,manifest)
        charts(runs,summary,group)
        if group=="main":
            shapes(runs)
        output[group]={}
        for st in STRATEGIES:
            rows=[r for r in summary if r["strategy"]==st]
            stats={k:median([r[k] for r in rows]) for k in ("best","wall_s","solve_s","optimizer_s","feasible")}
            stats.update(best_range=[min(r["best"] for r in rows),max(r["best"] for r in rows)],
                         targets={str(t):[r["i_"+str(t)] for r in rows] for t in (.455,.47)},
                         mechanical=sum(r["mechanical"] for r in rows),numerical=sum(r["numerical"] for r in rows))
            if group=="main":
                stats["fine_feasible"]=sum(r["fine_feasible"] for r in rows)
            output[group][st]=stats
    (ROOT/"results/aggregate.json").write_text(json.dumps(output,indent=2))
    print("Validated raw counts, generated summaries and figures.")
if __name__=="__main__":
    main()
