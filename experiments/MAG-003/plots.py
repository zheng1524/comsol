"""All panels consume saved signed outcomes. No reconstructed or scripted motion."""
import json,csv
from collections import Counter
import numpy as np
import matplotlib as mpl
mpl.use("Agg")
from matplotlib import pyplot as plt, font_manager as fm
from matplotlib.patches import Rectangle,Patch,Ellipse
from matplotlib.collections import PolyCollection
from matplotlib.colors import ListedColormap
from fields import fixed,decode,scores
from review import DATA,ROOT,REVIEW,TRACK,idof,START,runs,SEEDS,GROUPS,dump,csvout
from solid import C,VIEWS

OUT = ROOT/"figures"
OUT.mkdir(exist_ok=True)
FONT = next((n for n in ["Microsoft YaHei","DengXian","SimHei","Noto Sans CJK SC"] if
             n in [x.name for x in fm.fontManager.ttflist]),"DejaVu Sans")
ink,muted,teal,red,gold,blue = "#122D3F","#557084","#00796F","#C34343","#C77B0D","#295EB5"
cs = ["#F3F6F8","#67C7BA","#CC454D","#354B72","#8055A5","#F4A340"]
groups = dict(zip(GROUPS,["#617789",blue,"#9A52B0","#A0672A",red,teal]))
names = dict(C="粗空间",D="直接开放",P="分层释放",F="固定载荷",K="固定核",E="可变核")
mpl.rcParams.update({"font.family":FONT,"font.size":10,"text.color":ink,"axes.labelcolor":muted,
       "axes.edgecolor":"#C1CFD5","axes.spines.top":False,"axes.spines.right":False,
       "xtick.color":muted,"ytick.color":muted,"axes.titleweight":"bold","axes.titlelocation":"left",
       "axes.unicode_minus":False,"axes.titlepad":12,"axes.titlesize":13,"figure.dpi":110,
       "legend.frameon":False,"savefig.facecolor":"white"})
def read(p):
    return json.loads(p.read_text(encoding="utf8"))
def lines(p):
    return list(map(json.loads,p.read_text().splitlines()))
def table(p):
    with p.open(encoding="utf8") as f:
        return list(csv.DictReader(f))
def figure(title,desc,shape=(12.8,7)):
    f = plt.figure(figsize=shape)
    f.text(.054,.925,title,fontsize=19,weight="bold",va="center")
    f.text(.054,.864,desc,fontsize=10.8,color=muted,va="center")
    return f
def save(f,name):
    f.savefig(OUT/name,dpi=160)
    plt.close(f)
def phase(a):
    return np.where((a==2)&(np.indices(a.shape)[1]>=12),5,a)
def material(ax,r,title="",legend=False):
    a = np.asarray(r["labels"])
    ax.imshow(phase(a),origin="lower",extent=(0,24,0,8),cmap=ListedColormap(cs),vmin=-.5,vmax=5.5,
              interpolation="nearest")
    for k,name in ((3,"B"),(4,"P")):
        y,x = np.where(a==k)
        ax.text(x.mean()+.5,y.mean()+.5,name,ha="center",va="center",color="white",weight="bold",fontsize=9)
    ax.set_title(title,fontsize=11,pad=5)
    ax.set_xticks([]); ax.set_yticks([])
    for spine in ax.spines.values(): spine.set_visible(False)
def legend(f,x=.05,y=.035):
    f.legend(handles=[Patch(facecolor=cs[i],label=lab) for i,lab in
             [(1,"软材"),(2,"磁材 +X"),(5,"磁材 −X"),(3,"B  电池等效块"),(4,"P  PCB 等效块")]],
             ncol=5,loc="lower left",bbox_to_anchor=(x,y),columnspacing=1.8,fontsize=10)
def experiments():
    result = {}
    raw = list(runs())
    choices = {}
    for g,s,rows in raw:
        for r in rows:
            if r["score"] is not None:
                choices.setdefault(idof(r),r)
    valid = list(choices.values())
    def old(r):
        return all(t["arch_exchange"] for t in r["runs"])
    positive = [r for r in valid if all(min(t["step_mm"])>0 for t in r["runs"])]
    flat = [r for g,s,rows in raw for r in rows]
    result.update(total=len(flat),geom=sum(r["geometry"]=="ok" for r in flat),cache=sum(r["hit"] for r in flat),
        valid=sum(r["score"] is not None for r in flat),unique_valid=len(valid),
        positive=len(positive),new_positive=sum(not old(r) for r in positive),
        new_robust=sum(not old(r) and r["score"]>=.05 for r in positive),
        geometry=Counter(r["geometry"] for r in flat),forward=sum(r["forwards"] for r in flat),
        status=Counter(t["status"] for r in flat if not r["hit"] for t in r["runs"]),
        steps=sum(r["steps"] for r in flat),variants=Counter(r["op"] for r in flat if r["group"]=="E"))
    stats = table(DATA/"groups.csv")
    best = np.array([float(r["score"]) for r in stats]).reshape(3,6)
    result["median"] = dict(zip(GROUPS,np.median(best,axis=0)))
    result["different"] = len({r["design_sha"] for r in flat})
    result["e_children"] = sum(r["group"]=="E" and r["op"] in ("birth","delete","move_resize")
        and r["geometry"]=="ok" and r["design_sha"]!=rows[r["parent"]-1]["design_sha"]
        for g,s,rows in raw for r in rows)
    dump(DATA/"metrics.json",result)
    print(result)
    f = figure("同样的 64 次提交，哪些搜索更快找到可行结构？",
        "每条线为 3 个种子当前最优值的中位数。虚线标出 0.30 mm / 周期。两地面取较小步长，1 mm 有限元网格只用于初筛。")
    ax,bx = f.subplots(1,2)
    f.subplots_adjust(left=.085,right=.96,bottom=.18,top=.74,wspace=.24)
    limit = min(rows[-1]["elapsed_s"] for _,_,rows in raw)
    for g,col in groups.items():
        ys,ts = [],[]
        seconds = np.linspace(0,limit,700)
        for group,seed,rows in raw:
            if group!=g: continue
            vals = np.maximum.accumulate([r["score"] if r["score"] is not None else -np.inf for r in rows])
            ys.append(vals)
            idx = np.searchsorted([r["elapsed_s"] for r in rows],seconds,side="right")-1
            ts.append(np.where(idx>=0,vals[idx],np.nan))
        ax.step(range(1,65),np.median(ys,axis=0),where="post",color=col,lw=2,label=g+"  "+names[g])
        bx.step(seconds,np.median(ts,axis=0),where="post",color=col,lw=2)
    for a,title,xlabel in [(ax,"A   按候选数","累计提交数，含拒绝和重复"),(bx,"B   按并行运行的实耗时间","各组共同可比的秒数")]:
        a.set_title(title); a.set_xlabel(xlabel); a.grid(axis="y",alpha=.2)
        a.axhline(.3,color=muted,ls=":",lw=1); a.set_ylim(0,max(best.max()*.6,.4))
    ax.set_ylabel("最优端点下限  /  mm / 周期")
    f.legend(loc="lower center",ncol=6,bbox_to_anchor=(.5,.018))
    save(f,"03_search.png")
    f = figure("把步态留给观察，能多看到多少设计？",
        f"去重后 {len(valid)} 个结构通过双地面筛查。{len(positive)} 个在两端点每步均为正，其中 {result['new_positive']} 个未同时满足旧拱起与换撑条件。")
    ax,bx = f.subplots(1,2,gridspec_kw={"width_ratios":[1.25,1]})
    f.subplots_adjust(left=.09,right=.95,bottom=.15,top=.74,wspace=.3)
    for flag,c,m,label in [(True,blue,"o","两地均拱起换撑"),(False,red,"^","至少一地未达旧判据")]:
        pts = np.array([[t["mean_mm"] for t in r["runs"]] for r in valid if old(r)==flag])
        if len(pts): ax.scatter(*pts.T,s=22,color=c,alpha=.68,edgecolor="white",linewidth=.4,marker=m,label=label)
    ax.axhline(0,color=muted,lw=.9); ax.axvline(0,color=muted,lw=.9)
    ax.set(xlabel="参考地面 μ=0.55   /   mm / 周期",ylabel="低摩擦 μ=0.18   /   mm / 周期")
    ax.legend(loc="upper left",fontsize=9)
    ax.set_title("A   右上方代表两地平均净前进")
    for i,g in enumerate(GROUPS):
        for j in range(3):
            bx.scatter(i+(j-1)*.17,best[j,i],s=52,marker=["o","s","^"][j],
                       color=groups[g],label=f"种子 {SEEDS[j]}" if i==0 else None)
        bx.hlines(np.median(best[:,i]),i-.32,i+.32,color=ink,lw=1.5)
    bx.set_xticks(range(6),[g+"\n"+names[g] for g in GROUPS])
    bx.tick_params(axis="x",labelsize=9)
    bx.grid(axis="y",alpha=.18); bx.set_ylim(0,best.max()*1.18)
    bx.set_ylabel("两地较小均值  /  mm / 周期")
    bx.set_title("B   每组最优，短横线为三次中位数")
    bx.legend(ncol=3,loc="upper left",fontsize=8,columnspacing=.4)
    save(f,"04_modes.png")
    return raw

def evolution(raw):
    # Show a real E lineage, regardless of which search produced the printed part.
    g,s,rows = max((x for x in raw if x[0]=="E"),key=lambda x:max(r["score"] or -1 for r in x[2]))
    top = max((r for r in rows if r["score"] is not None),key=lambda r:r["score"])
    lineage = []
    r = top
    while True:
        lineage.append(r)
        if not r["parent"]: break
        r = rows[r["parent"]-1]
    lineage.reverse()
    dump(DATA/"lineage.json",lineage)
    chosen = [lineage[i] for i in np.unique(np.rint(np.linspace(0,len(lineage)-1,min(len(lineage),4))).astype(int))]
    f = figure("函数如何改变实体，只看真实亲子记录",
        f"E 组 · 种子 {s} · 谱系共 {len(lineage)} 个节点，图示节选。椭圆为局部核的一倍标准差，色阶仅表示同一张图内的排序。")
    axes = f.subplots(3,len(chosen),squeeze=False)
    f.subplots_adjust(left=.13,right=.97,bottom=.12,top=.785,hspace=.22,wspace=.12)
    text = dict(anchor="起点",layout="移动载荷",birth="新增核",delete="删核",move_resize="移动 / 缩放",weight="核权重",polynomial="全局系数")
    for col,r in enumerate(chosen):
        d = r["genome"]
        y,x = np.mgrid[0:8:90j,0:24:270j]
        for i,v in enumerate(scores(d,x,y)):
            a = axes[i,col]
            a.imshow(v,origin="lower",extent=(0,24,0,8),cmap="viridis",aspect="auto")
            for cx,cy,sx,sy,_,_ in d["basis"]:
                a.add_patch(Ellipse((cx,cy),sx*2,sy*2,fill=False,lw=1.2,ec="white",ls="--"))
            a.set(xticks=[],yticks=[])
        axes[0,col].set_title(f'#{r["n"]}   {text[r["op"]]} · {len(d["basis"])} 核',fontsize=11,pad=8)
        material(axes[2,col],r)
        axes[2,col].set_xlabel(f'{r["score"]:.3f} mm / 周期',color=ink)
    for i,label in enumerate(("占据评分","磁材评分","离散实体")):
        axes[i,0].set_ylabel(label,rotation=0,labelpad=35,color=ink,va="center")
    legend(f,.20,.01)
    save(f,"02_evolution.png")

def pilot():
    f = figure("先查物理，再选共同起点","横向无摩擦时不应凭空加速。时间步和几何加密分开检验，颜色表示同一试件。")
    axes = f.subplots(1,3)
    f.subplots_adjust(left=.08,right=.96,bottom=.19,top=.73,wspace=.35)
    d = read(DATA/"unit.json")
    t = np.array([.2,.55,.8])
    xx = np.linspace(.1,.9)
    ax = axes[0]
    ax.plot(xx,np.maximum(0,xx-.55),c=muted,ls="--",label="库仑阈值解析解")
    ax.scatter(t,[d[f"slide_{r}_m_s"] for r in t],c=teal,s=55,zorder=4,label="接触核")
    ax.set_title("A   滑块何时开始滑动")
    ax.set(xlabel="切向 / 法向载荷",ylabel="1 秒后滑速  /  m / s")
    ax.legend(fontsize=9)
    pilot = lines(DATA/"panel.jsonl")
    chk = lines(DATA/"pilot_checks.jsonl")+lines(DATA/"anchor.jsonl")
    for i,e in enumerate(VIEWS):
        ax = axes[i+1]
        ax.set_title(["B   参考地面","C   低摩擦地面"][i])
        for j,p in enumerate([9,11,19]):
            more = {r["test"]:r["mean_mm"] for r in chk if r["case"]==p and r["env"]==e}
            v = [pilot[p]["runs"][i]["mean_mm"]]+[more[k] for k in ("half","long","mesh")]
            if p==19: v.append(more["mesh3"])
            ax.plot(range(len(v)),v,color=[blue,red,teal][j],marker=["s","^","o"][j],lw=2,label=f"预检 {p}")
        ax.set_xticks(range(5),["原始","时间\n步减半","十周期","0.5\nmm","1/3\nmm"],fontsize=9)
        ax.set_ylabel("平均步长  /  mm / 周期")
        ax.set_ylim(bottom=0,top=.38 if i==0 else .19)
        if i==1: ax.legend(loc="upper right",fontsize=9)
    for ax in axes: ax.grid(axis="y",alpha=.18)
    f.text(.083,.048,"19 号在两个端点通过预检。无场漂移与零摩擦质心极差见原始校核表。首三列采用同一 1 mm 网格。",color=muted)
    save(f,"01_checks.png")

if __name__=="__main__":
    pilot()
    evolution(experiments())
