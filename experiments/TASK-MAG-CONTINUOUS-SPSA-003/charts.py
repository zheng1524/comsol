"""Scientific figures from the locked ledger. No optimization or solver calls."""
import csv,json,sys
import numpy as np
from figures import plt,INK,TEAL,ACCENT,MAG,MUTED,PURPLE,RULE,DPI
from solve import HERE
from matplotlib.patches import Rectangle
from matplotlib.colors import TwoSlopeNorm
from matplotlib.ticker import MaxNLocator

def decorate(ax,title,x="",y=""):
    ax.set_title(title,loc="left",weight="bold",fontsize=12,pad=12,color=INK)
    ax.grid(axis="y",color=RULE,lw=.6);ax.set_axisbelow(True)
    ax.set_xlabel(x);ax.set_ylabel(y)
    ax.spines["left"].set_visible(False)

def dashboard(out,db):
    fig,ax=plt.subplots(2,2,figsize=(12.6,8))
    fig.subplots_adjust(top=.865,left=.084,right=.967,hspace=.55,wspace=.26,bottom=.135)
    fig.text(.04,.94,"带载爬行前的四项检查",fontsize=19,weight="bold")
    fig.text(.963,.94,"COMSOL 6.1    /    名义摩擦 0.35    /    周期 120 ms",ha="right",color=MUTED)
    a=ax[0,0]
    with np.load(out/"raw/strip.npz") as z:
        t=z["t"];T=float(z["period"]);d=z["data"]
        m=1e9*.003*np.gradient(d[:,6],t,edge_order=2)
    x=360*t/T
    a.plot(x,132*np.sin(np.deg2rad(x)),color=INK,lw=2,label="初始偶极矩 × 外场")
    a.scatter(x[::8],m[::8],s=25,ec=ACCENT,fc="white",label="角动量变化率",zorder=5)
    a.set_xticks([0,90,180,270,360]);a.set_xlim(-5,365)
    a.legend(frameon=False,ncol=1,fontsize=9,loc="upper right")
    decorate(a,"01    自由磁条的力矩随外场换向","相对初始磁化方向的场角 (°)","力矩 (nN·m)")
    a=ax[0,1]
    with np.load(out/"raw/slider.npz") as z:
        t=z["t"];T=float(z["period"]);d=z["data"]
        a.plot(t/T,-d[:,25]/d[:,1]/9.81,color=ACCENT,lw=1.6,label="摩擦力反向值 / 自重")
        a.step([0,2,3,4],[0,.1,.55,.55],where="post",lw=1.3,color=INK,label="水平载荷 / 自重")
        a.set_xlim(0,4.05);a.set_ylim(-.06,.64);a.set_xticks([0,1,2,3,4])
        a.axhline(.35,color=MUTED,lw=.7,ls="--")
    a.legend(frameon=False,loc="upper left",fontsize=9)
    decorate(a,"02    滑块从微滑过渡到持续滑移","时间 t / T","力与自重之比")
    a=ax[1,0]
    for k,label,c,ls in zip(["zero","free","off"],["名义","零摩擦","无场"],[MAG,ACCENT,INK],["-","-","--"]):
        with np.load(out/"raw"/(k+".npz")) as z:
            i=4*int(z["fpc"]);x=z["t"][i:]/float(z["period"]);v=z["com"][i:,0]
            a.plot(x,v-v[0],label=label,color=c,ls=ls,lw=1.8)
    a.legend(frameon=False,ncol=3,fontsize=9,loc="upper left")
    a.set_xticks([4,5,6,7,8]);a.set_ylim(-.065,.68)
    decorate(a,"03    无场与零摩擦对照均接近零位移","时间 t / T","计分段质心位移 (mm)")
    a=ax[1,1]
    keys=["zero","repeat","half","mesh","long","penalty","stiff"]
    vals=np.array([db[k]["S"] for k in keys])
    a.bar(np.arange(len(keys)),vals,color=[MAG,TEAL,TEAL,TEAL,TEAL,"#c98243","#c98243"],width=.65)
    a.set_xticks(range(len(keys)),["基准","重跑","减步","加密","8 周期","罚刚度\n×2","模块刚度\n×10"],fontsize=9)
    for i,v in enumerate(vals):a.text(i,v+.003,f"{v:.4f}",fontsize=8.7,ha="center")
    a.set_ylim(0,.137)
    decorate(a,"04    时间步和罚刚度对步长影响较大","","步长 (mm/周期)")
    fig.text(.044,.04,"力矩由自由磁条的角动量求导。柱形图绿色为数值复核，棕色为物理模型参数检查。图中全部运动读数来自独立初态的 COMSOL 解。",color=MUTED,fontsize=9.5)
    fig.savefig(out/"figures"/"checks.png",dpi=DPI);plt.close(fig)

def comparison(out,db):
    groups=["B","A","F","D","N"]
    env=["nominal","low","high","H1","H2","H3"]
    fig=plt.figure(figsize=(13.2,8.4))
    fig.text(.037,.936,"同一构型在六种工况下能否稳定前进",fontsize=19,weight="bold")
    fig.text(.967,.938,"独立复评    /    种子 23    /    mm 每周期",ha="right",color=MUTED,fontsize=11)
    a=fig.add_axes([.23,.418,.735,.414]);a.set_xlim(-.5,5.5);a.set_ylim(4.58,-.5)
    a.set_axis_off()
    mx=max([.05]+[abs(db[g+"_"+e]["S"] or 0) for g in groups for e in env])
    for j,lab in enumerate(["名义  0.35","低摩擦  0.18","高摩擦  0.55","留出 H1","留出 H2","留出 H3"]):
        a.text(j,-.78,lab,ha="center",weight="bold",color=INK if j<3 else PURPLE,fontsize=10.5)
    for i,(g,title) in enumerate(zip(groups,["初始构型","自适应 · 多工况","统一升阶 · 多工况","直接九维 · 多工况","自适应 · 名义工况"])):
        a.text(-.62,i,g+"    "+title,ha="right",va="center",fontsize=11,weight="bold" if g=="A" else "normal")
        for j,e in enumerate(env):
            r=db[g+"_"+e];s=r["S"];status=r["status"];ok=status=="stable"
            if ok:
                color=plt.cm.GnBu(.21+.7*max(0,s/mx));fg="white" if s/mx>.68 else INK
            else:
                color="#f9e6d0" if status=="slow_or_unstable" else "#eed7d2" if status=="physical_failure" else "#e3e7ea";fg=INK
            a.add_patch(Rectangle((j-.47,i-.456),.94,.912,fc=color,lw=0))
            a.text(j,i-.11,f"{s:+.4f}" if s is not None else "—",ha="center",va="center",color=fg,weight="bold",fontsize=13)
            a.text(j,i+.208,{"stable":"稳定","slow_or_unstable":"慢或不稳","physical_failure":"物理失效"}.get(status,"无读数"),color=fg,fontsize=8.5,ha="center",va="center")
    a.axvline(2.5,color=PURPLE,lw=1.2)
    b=fig.add_axes([.095,.135,.535,.195])
    names=["nominal","repeat","half","mesh","long"]
    for j,(k,caption,col,marker) in enumerate(zip(names,["主设置","重跑","减步","加密","8 周期"],[INK,"#d4a338",ACCENT,PURPLE,TEAL],["o","+","D","^","s"])):
        vals=[]
        for g in groups:
            key=k if g=="B" and k!="nominal" else g+"_"+k
            s=db[key]["S"];vals.append(np.nan if s is None else s)
        b.scatter(np.arange(5)+(j-2)*.11,vals,color=col,s=42,label=caption,marker=marker,zorder=5)
    b.set_xticks(range(5),groups);b.set_xlim(-.48,4.48)
    b.yaxis.set_major_locator(MaxNLocator(4))
    decorate(b,"名义工况下的四项独立数值复核","","步长 (mm/周期)")
    b.legend(ncol=5,loc="upper center",bbox_to_anchor=(.5,-.151),frameon=False,fontsize=9)
    c=fig.add_axes([.70,.135,.265,.195])
    x=np.arange(5)
    for j,(part,label,color) in enumerate(zip([env[:3],env[3:]],["共同","留出"],[MAG,PURPLE])):
        v=[sum(db[g+"_"+e]["status"]=="stable" for e in part) for g in groups]
        c.bar(x+(j-.5)*.34,v,.315,label=label,color=color)
    c.set_xticks(x,groups);c.set_ylim(0,3.3);c.set_yticks(range(4))
    decorate(c,"每组三个工况中的稳定数")
    c.legend(ncol=2,bbox_to_anchor=(.5,-.151),loc="upper center",frameon=False,fontsize=9)
    fig.text(.048,.018,"单元格给出有符号步长。留出组只含三个预设组合。下方的点反映名义工况数值波动，不能代替其他工况的误差界。",color=MUTED,fontsize=9)
    fig.savefig(out/"figures"/"cross.png",dpi=DPI);plt.close(fig)

def costs(out,db):
    methods=["A","F","D","N"]
    groups=["预检","A","F","D","N","独立复评","最终核验","再减步"]
    n=np.zeros((len(groups),3));sec=n.copy()
    for r in db.values():
        p=r["phase"]
        j=groups.index(r["group"]) if p=="train" else {"preflight":0,"review":5,"audit":6,"extra":7}[p]
        n[j]+=np.array([1,r["solve_attempt"],int("raw" in r)])
    with (out/"cost.csv").open() as f:
        for r in csv.DictReader(f):
            p=r["phase"];j=groups.index(r["group"]) if p=="train" else {"preflight":0,"review":5,"audit":6,"extra":7}[p]
            t=float(r["integrate_s"]);read=float(r["read_s"])
            sec[j]+=np.array([t,read,max(0,float(r["wall_s"])-t-read)])/60
    fig,axes=plt.subplots(1,2,figsize=(12.8,5.2))
    fig.subplots_adjust(left=.06,right=.975,bottom=.235,top=.8,wspace=.19)
    x=np.arange(len(groups))
    for i,(title,color) in enumerate(zip(["名额","进入求解","有效读数"],[MUTED,MAG,"#47a799"])):
        axes[0].bar(x+.25*(i-1),n[:,i],.24,color=color,label=title)
    for j,row in enumerate(n):axes[0].text(j,max(row)+.7,"/".join(str(int(v)) for v in row),ha="center",fontsize=8)
    for i,(title,color) in enumerate(zip(["时间积分","读数","启动、建模、保存等"],[MAG,"#47a799","#dca75d"])):
        axes[1].bar(x,sec[:,i],.57,bottom=sec[:,:i].sum(1),label=title,color=color)
    for j,row in enumerate(sec):axes[1].text(j,sum(row)+2,f"{sum(row):.1f}",fontsize=9,ha="center")
    for a,title in zip(axes,["求解名额与实际调用","逐作业累计分钟数"]):
        a.set_xticks(x,groups,fontsize=9);a.set_ylim(0,a.get_ylim()[1]*1.1)
        decorate(a,title)
        a.legend(loc="upper center",bbox_to_anchor=(.5,-.1),ncol=3,frameon=False,fontsize=9)
    fig.text(.035,.933,"计算成本与失败计费",fontsize=18,weight="bold")
    fig.text(.035,.049,"并行作业耗时会重叠。读数包含物理失效，启动失败占用名额。此图统计统一动力学作业，开发探针和独立伴随检查另计。",color=MUTED,fontsize=9.5)
    fig.savefig(out/"figures"/"cost.png",dpi=DPI);plt.close(fig)

if __name__=="__main__":
    out=HERE/"results"; (out/"figures").mkdir(exist_ok=True)
    rows=[json.loads(s) for s in (out/"evaluations.jsonl").read_text(encoding="utf8").splitlines()]
    db={r["id"]:r for r in rows}
    dashboard(out,db)
    if "--complete" in sys.argv:comparison(out,db);costs(out,db)
