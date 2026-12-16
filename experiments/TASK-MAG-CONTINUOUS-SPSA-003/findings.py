"""Portable static figures derived from the committed traces and center vectors."""
import csv,gzip,json,collections
import numpy as np
from figures import plt,INK,TEAL,MAG,MUTED,RULE,PURPLE,ACCENT,DPI,designs
from charts import decorate
from report_data import OUT,GROUPS
from pilot import load
from matplotlib.ticker import PercentFormatter

dest=OUT/"figures"
dest.mkdir(exist_ok=True)
db={r["id"]:r for r in map(json.loads,(OUT/"evaluations.jsonl").read_text("utf8").splitlines())}
traces=collections.defaultdict(list)
with gzip.open(OUT/"traces.csv.gz","rt",encoding="ascii") as fp:
    for r in csv.DictReader(fp):
        if r["id"] in {"B_nominal","A_nominal","N_nominal","B_H1","A11_minus"}:
            traces[r["id"]].append([float(r[k]) for k in ("t_s","com_x_mm","normal_rear_N","normal_front_N")])

def score_window(name):
    f=db[name]["fpc"]
    return np.array(traces[name])[4*f:].T

def header(title,sub):
    fig,axes=plt.subplots(2,2,figsize=(13,8.25))
    fig.subplots_adjust(top=.802,left=.074,right=.954,bottom=.118,hspace=.62,wspace=.245)
    fig.text(.036,.94,title,fontsize=19.5,fontweight="bold")
    fig.text(.037,.891,sub,fontsize=10.2,color=MUTED)
    return fig,axes.flatten()

def overview():
    fig,(a,b,c,d)=header("名义工况下，A 的步长接近基准的两倍",
             "同一周期相位比较整机质心。B 为初始构型，A 为多工况自适应组，N 仅在名义工况训练。所有设计从静止独立求解。")
    decorate(a,"整机质心在四周期内的水平位移","计分周期","位移（mm）")
    for g,color in zip("BAN",[MUTED,TEAL,PURPLE]):
        t,x,*_=score_window(g+"_nominal")
        dx=x-x[0];u=(t-t[0])/.12
        a.plot(u,dx,lw=1.7,color=color);a.scatter(u[::60],dx[::60],s=20,color=color)
        a.text(4.08,dx[-1]+dict(N=.014,A=-.02,B=0)[g],f"{g}  {dx[-1]:.3f}",va="center",fontsize=9,color=color,weight="bold")
    a.set(xlim=(-.03,4.93),xticks=range(5),ylim=(-.03,1.13))
    decorate(b,"正向运动减去回滑，得到净步长","平均每周期（mm）")
    for j,g in enumerate("NAB"):
        r=db[g+"_nominal"];r0=np.mean(r["recoil_mm"]);pos=r["S"]+r0
        b.barh(j,pos,.43,color="#afdad4");b.barh(j,-r0,.43,color="#d3815e")
        b.scatter(r["S"],j,marker="D",s=50,color=INK,zorder=4)
        b.text(r["S"],j+.32,f'{r["S"]:.4f}',ha="center",fontsize=9.4,color=INK,weight="bold")
        b.text(-r0-.005,j,f"−{r0:.4f}",ha="right",va="center",fontsize=9.2,color="#9a4026")
    b.axvline(0,lw=1,color=MUTED);b.set(xlim=(-.179,.315),ylim=(-.52,2.74),yticks=range(3),yticklabels=list("NAB"))
    b.text(.01,1.008,"橙色为回滑，青色为正向运动，菱形为净步长",transform=b.transAxes,fontsize=8.3,color=MUTED)
    decorate(c,"相同名义构型，时间步逐档减半","目标时间步（ms）","步长（mm/周期）")
    for g,color,offset in zip(GROUPS,[MUTED,TEAL,ACCENT,MAG,PURPLE],[0,0,-.007,.009,0]):
        row=[db[g+"_nominal"],db["half" if g=="B" else g+"_half"],db[g+"_quarter"]]
        y=[r["S"] for r in row]
        c.plot(range(3),y,lw=1.8,color=color,marker="o",ms=4)
        c.text(2.08,y[-1]+offset,f"{g}  {y[-1]:.4f}",color=color,va="center",fontsize=9.4,weight="bold")
    c.set(xlim=(-.1,2.7),xticks=[0,1,2],xticklabels=["1.00","0.50","0.25"],ylim=(.072,.275))
    decorate(d,"A 与统一升阶组 F 的差值会变号","名义复核设置","A − F（µm/周期）")
    ids=["nominal","half","quarter","mesh","long"]
    diff=np.array([db["A_"+k]["S"]-db["F_"+k]["S"] for k in ids])*1000
    d.bar(range(5),diff,.56,color=[TEAL if v>0 else ACCENT for v in diff])
    d.axhline(0,lw=1,color=MUTED)
    d.set(xticks=range(5),xticklabels=["主设置","半步","四分之一步","加密网格","八周期"],ylim=(-5,9))
    for x,y in enumerate(diff):
        d.text(x,y+(.38 if y>=0 else -.38),f"{y:+.2f}",ha="center",va="bottom" if y>=0 else "top",fontsize=10,weight="bold")
    fig.text(.038,.024,"上排采用 1 ms 主设置，正、负方向增量由保存的质心轨迹逐段求和。下排每点均为独立 COMSOL 求解，未按复核结果调整设计。",fontsize=9.5,color=MUTED)
    fig.savefig(dest/"findings.png",dpi=DPI);plt.close(fig)

def checks():
    fig,(a,b,c,d)=header("哪些结果需要保留判断",
                "训练未完成、已收敛但步态不稳、瞬时失去支撑和统计窗口敏感是四类不同问题。以下均保留冻结判据与原始分数。")
    decorate(a,"训练中没有分数的端点","训练轮次")
    a.set(ylim=(-.5,3.6),yticks=range(4),yticklabels=list("NDFA"),xlim=(.4,12.6),xticks=range(1,13))
    for j,g in enumerate("NDFA"):
        for t in range(1,13):
            for side,offset in [("plus",.16),("minus",-.16)]:
                r=db[f"{g}{t:02}_{side}"]
                fail=r.get("failure_stage")
                a.scatter(t,j+offset,marker="x" if fail else "o",s=44 if fail else 15,
                    color={"session_interruption":ACCENT,"compiler_startup":PURPLE}.get(fail,"#83b6b0"),zorder=4)
    a.text(.01,1.009,"每行上方为正侧，下方为负侧。紫叉为编译故障，红叉为中断。",transform=a.transAxes,fontsize=8.3,color=MUTED)
    decorate(b,"D05 正侧的步长极差超过 0.08 mm","计分周期","步长（mm）")
    r=db["D05_plus"];v=r["steps_mm"]
    b.bar(range(1,5),v,color=[ACCENT if q==min(v) else MAG for q in v],width=.52)
    b.set(xticks=range(1,5),ylim=(0,.158))
    for j,y in enumerate(v):b.text(j+1,y+.005,f"{y:.4f}",ha="center",fontsize=9)
    b.axhline(r["S"],lw=1,ls="--",color=TEAL)
    decorate(c,"A11 负侧有三个采样时刻法向反力为零","仿真时间（s）","支撑力 / 自重")
    t,_,rear,front=score_window("A11_minus")
    w=(rear+front)/(db["A11_minus"]["mass_mg"]*9.81e-6)
    c.plot(t,w,color=MAG,lw=1.05)
    hit=w<1e-4
    c.scatter(t[hit],w[hit],s=39,color=ACCENT,zorder=4)
    c.set(xlim=(.48,.96),xticks=[.49,.61,.73,.85,.96],ylim=(-.13,max(w)*1.14))
    c.text(.01,1.012,"红点为低于自重万分之一的四帧。0.73 s 时反力仍大于零。",transform=c.transAxes,fontsize=8.3,color=MUTED)
    decorate(d,"B 在 H1 的首周期对统计窗口敏感","首个计分周期内的时间（ms）","前半身法向冲量占比")
    t,_,rear,front=score_window("B_H1")
    h=np.stack([rear,front],axis=1)[:61]
    for stride,color in [(1,TEAL),(2,ACCENT)]:
        m=(h[:-1]+h[1:]).reshape(-1,stride,2).sum(axis=1)
        d.plot(np.arange(1,len(m)+1)*stride*2,m[:,1]/m.sum(axis=1),color=color,lw=1.55,label=f"{stride*2} ms")
    for v in [.4,.6]:d.axhline(v,lw=1,color=MUTED,ls="--")
    d.set(ylim=(.12,.95),xlim=(0,120),yticks=[.2,.4,.6,.8]);d.yaxis.set_major_formatter(PercentFormatter(1))
    d.legend(loc="upper left",ncol=2,frameon=False,fontsize=9)
    fig.text(.038,.024,"右下图用同一条轨迹分段积分。合并为 4 ms 区间只检查统计敏感性，未改变时间积分、支撑门槛或原有评分。",fontsize=9.5,color=MUTED)
    fig.savefig(dest/"limitations.png",dpi=DPI);plt.close(fig)

if __name__=="__main__":
    overview();checks()
    centers=load(OUT/"centers.json")
    designs([(g+"    "+label,centers[g],.5) for g,label in zip(GROUPS,
             ["初始构型","多工况筛选","统一升阶","直接九维","名义工况筛选"])],dest/"all_designs.png")
