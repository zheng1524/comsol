"""Draw the endpoint diagnosis from the published numeric tables alone."""
from pathlib import Path
import argparse, csv, json
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.font_manager import fontManager
from matplotlib.patches import Rectangle

def rows(p):
    with p.open(encoding='utf-8-sig') as stream:return list(csv.DictReader(stream))

def plot(d,out):
    obs=rows(d/'B0_output_index.csv')
    steps=rows(d/'B0_steps.csv')
    meta=json.loads((d/'B0_endpoint.json').read_text(encoding='utf-8'))
    assert len(steps)==len(obs)==1201 and meta['status']=='STOPPED'
    x=np.array([int(r['frame']) for r in obs])
    difference=np.array([float(r['listed_minus_added_fs']) for r in obs])
    split=next(i for i,r in enumerate(obs) if r['out_kind']=='separate')
    assert split==1030 and steps[-1]['step']=='1201' and int(steps[-1]['line'])==int(obs[-1]['out_line'])+1
    font=next(f for f in ['Microsoft YaHei','Noto Sans CJK SC','Source Han Sans CN','SimHei','PingFang SC'] if f in {v.name for v in fontManager.ttflist})
    plt.rcParams.update({'font.family':font,'font.size':11,'axes.unicode_minus':False})
    ink='#142e42';slate='#4b6476';teal='#007b75';rust='#b6491c';grey='#dce5eb';shade='#f9ece5'
    fig=plt.figure(figsize=(12,7.2),facecolor='#ffffff')
    def label(x,y,msg,size=10,color=ink,bold=False,**kw):
        fig.text(x,y,msg,fontsize=size,color=color,fontweight=('bold' if bold else 'normal'),va='center',**kw)
    label(.048,.946,'MAG-017D    /    B0      ·      时间步审计',11,teal,True)
    label(.95,.946,'STOPPED     /     已停发',11,rust,True,ha='right')
    label(.046,.873,'输出到 1.200 秒，求解器多走了一步',23,ink,True)
    label(.048,.812,'内部步号、输出标记与保存的时间表分别核对。全程步长 1 ms，Tfail 与 NLfail 均为 0。',11,slate)
    ax=fig.add_axes([.05,.565,.897,.158])
    ax.set(xlim=(0,1215),ylim=(0,2));ax.axis('off')
    ax.add_patch(Rectangle((1,.82),1029,.39,color=teal,lw=0))
    ax.add_patch(Rectangle((1030,.82),171,.39,color=rust,lw=0))
    ax.text(8,1.64,'日志中 out 标记的位置',color=ink,fontsize=12,fontweight='bold',va='center')
    ax.text(510,1.015,'1–1029 ms    /    与同名步同行',ha='center',va='center',color='white',fontsize=10.5)
    ax.text(1115,1.015,'171 帧分行',color='white',va='center',ha='center',fontsize=10)
    for i in [0,300,600,900,1030,1200]:
        ax.plot([i,i],[.61,.78],lw=.8,color=slate)
        ax.text(i,.41,str(i),va='center',ha='center',color=rust if i>=1030 else slate,fontsize=10)
    ax.text(1200,1.64,'输出时刻（ms）',ha='right',va='center',color=slate,fontsize=10)
    label(.05,.532,'最后三条关键记录',12,ink,True)
    label(.53,.532,'双精度累加复核',12,ink,True)
    label(.05,.488,'原日志行号和累计计数',9.5,slate)
    label(.53,.488,'指定时刻减去逐步累加时刻（飞秒，1 fs = 1e-15 s）',9.5,slate)
    tab=fig.add_axes([.05,.179,.432,.275]);tab.axis('off')
    data=[['行号','记录','秒','Res','Jac','Sol']]
    def record(r):
        return [r['line'],'步 '+r['step'],f"{float(r['t_ms'])/1000:.3f}",r['res'],r['jac'],r['sol']]
    data.extend([record(steps[-2]),[obs[-1]['out_line'],'out','1.200','—','—','—'],record(steps[-1])])
    for i,r in enumerate(data):
        y=.875-i*.245
        tab.add_patch(Rectangle((0,y-.119),1,.238,facecolor=['#edf3f5','#f8fafb','#f8fafb',shade][i],edgecolor='none'))
        for j,(v,z) in enumerate(zip(r,[.085,.269,.46,.615,.764,.91])):
            tab.text(z,y,v,color=[slate,ink,slate,rust][i],ha='center',va='center',fontsize=9.5 if j==1 else 10,
                     fontweight='bold' if i==3 or i==0 else 'normal')
    chart=fig.add_axes([.567,.212,.38,.233])
    chart.set(xlim=(980,1204),ylim=(-2,24),xticks=[980,1030,1100,1150,1200],yticks=[0,5,10,15,20])
    chart.axvspan(1030,1200,color='#fdf5f1')
    chart.set_axisbelow(True);chart.grid(axis='y',color=grey,lw=.8)
    chart.plot(x[:split+1],difference[:split+1],lw=1.9,color=teal)
    chart.plot(x[split:],difference[split:],lw=1.9,color=rust)
    for i in [split,1200]:
        chart.plot(i,difference[i],'o',ms=5,color=rust)
    chart.annotate('1030 ms 分行',xy=(1030,difference[1030]+.35),xytext=(1019,8.6),ha='center',
                   arrowprops=dict(arrowstyle='-',color=rust,lw=.85),fontsize=9,color=rust)
    chart.text(1190,21.4,f'{difference[-1]:.2f}',ha='right',fontsize=10,color=rust,fontweight='bold')
    for spine in chart.spines.values():spine.set_visible(False)
    chart.tick_params(axis='both',length=0,labelsize=9,colors=slate,pad=6)
    label(.05,.133,'第 1201 步实际增加 7 次残差计算、6 次雅可比计算和 12 次线性求解。',10,ink,True)
    label(.05,.073,'右图仅作时间算术诊断，未改写求解记录。0 ms 有独立初始输出。输出齐全不能代替内部步序验收。',9.5,slate)
    fig.savefig(out,dpi=142,facecolor='white')
    plt.close(fig)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('evidence',type=Path)
    p.add_argument('png',type=Path)
    args=p.parse_args();plot(args.evidence,args.png)
