"""Create the diagnostic figures from saved outputs. These are simulated trajectories."""
from analyse import P, DATA as R, read, rows, X0,X1
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.lines import Line2D
plt.rcParams.update({'font.family':'sans-serif','font.sans-serif':['Microsoft YaHei','Noto Sans CJK SC','DejaVu Sans'],
    'axes.unicode_minus':False,'font.size':10,'axes.spines.top':False,'axes.spines.left':False,
    'axes.spines.right':False,'axes.edgecolor':'#B8C8D3','axes.labelcolor':'#415C72',
    'xtick.color':'#415C72','ytick.color':'#415C72','xtick.major.size':0,'ytick.major.size':0})
ink='#142F47'
note='#4A677C'
grid='#DCE5EC'
grey='#667D91'
blue='#165BAC'
teal='#027B70'
plum='#AB3564'
plt.rcParams.update({'text.color':ink})
def label(f,x,y,s,size=11,c=ink,b=False,ha='left'):
    f.text(x,y,s,ha=ha,va='center',fontsize=size,color=c,fontweight='bold' if b else 'normal')
def line(f,y):
    f.add_artist(Line2D([.04,.96],[y,y],color=grid,lw=1,transform=f.transFigure))
def start(size,title,sub,area):
    f=plt.figure(figsize=size,facecolor='white')
    label(f,.04,.944,title,21,ink,True)
    label(f,.96,.945,area,11,teal,True,'right')
    label(f,.04,.89,sub,11,note)
    line(f,.856)
    return f
def bar(ax,vals,names,colors,limit=None):
    lo,hi=limit or (min([0]+vals),max([0]+vals))
    width=hi-lo
    ax.set_xlim(lo-.19*width,hi+.21*width)
    y=np.arange(len(vals))[::-1]
    ax.set_ylim(-.54,len(vals)-.44)
    ax.spines['bottom'].set_visible(False)
    ax.axvline(0,color=grey,lw=.85,zorder=-1)
    ax.barh(y,vals,height=.44,color=colors)
    for pos,value,c in zip(y,vals,colors):
        right=value>=0
        ax.text(value+(.018 if right else -.018)*width,pos,f'{value:+.3f}',color=c,
            va='center',ha='left' if right else 'right',fontsize=10.5,weight='bold')
    ax.set_yticks(y,labels=names)
    ax.set_xticks([])
def flow():
    f=start((13.4,8.7),'同一次改形，换了驱动后还有效吗？',
      '019 A 与第 1 轮风险修正件使用同一充磁角。上图展示各自从第 4 周期末算起的质心位移，两图纵轴范围不同。','驱动诊断   /   01')
    for k,code in enumerate((X0,X1)):
        u=.04+.482*k
        gain=R['P-'+code]['D4_mm']-R['A-'+code]['D4_mm']
        label(f,u,.812,['原均匀场   ·   120 ms，渐启','当前球磁场   ·   150 ms，预加载'][k],13,ink,True)
        label(f,u+.431,.812,f'变化  {gain:+.4f} mm/周期',12,teal if gain>0 else plum,True,'right')
        ax=f.add_axes([u+.035,.562,.385,.198])
        ax.set_axisbelow(True)
        ax.grid(axis='y',color=grid,lw=.8)
        ax.axhline(0,color=grey,lw=.85)
        for n,color,sty in [('A',grey,'--'),('P',teal if k==0 else plum,'-')]:
            q=read(n+'-'+code)
            T=int(code[1:-1])
            t=q['ms']/T
            mask=t>=4
            x=q['X_mm'][mask]
            x=x-x[0]
            ax.plot(t[mask],x,ls=sty,color=color,lw=2)
            ax.scatter(np.arange(5,9),x[T//3::T//3],c=color,s=19,clip_on=False,zorder=3)
        ax.set_ylabel('纵向位移  /  mm')
        ax.set_xlim(4,8.03)
        ax.set_xticks([4,5,6,7,8],labels=['4T','5T','6T','7T','8T'])
        da,dp=[R[n+'-'+code]['D4_mm'] for n in ('A','P')]
        label(f,u+.055,.495,f'┄  019 A    {da:+.3f}',11,grey,True)
        label(f,u+.23,.495,f'━  修正件    {dp:+.3f}   mm/周期',11,teal if k==0 else plum,True)
    line(f,.465)
    label(f,.04,.423,'固定 150 ms 与预加载，只改磁场',13,ink,True)
    label(f,.04,.383,'019 A 自研仿真，按均方根匹配圆形与椭圆形场',10.5,note)
    currents=['U150P','M150P','L150P','E150P','S150P']
    vals=[R['A-'+code]['D4_mm'] for code in currents]
    bar(f.add_axes([.148,.118,.326,.238]),vals,['强圆场','强椭圆场','弱圆场','弱椭圆场','球磁场'],
        [teal if v>=0 else plum for v in vals])
    label(f,.522,.423,'COMSOL 的四组同构型对照',13,ink,True)
    label(f,.522,.383,'●  原均匀场',10.5,teal,True)
    label(f,.645,.383,'●  当前球磁场',10.5,plum,True)
    label(f,.787,.383,'已完成的仿真轨迹',10.5,note)
    h={(t['name'],t['drive']):float(t['D4_mm']) for t in rows(P/'comsol.csv')}
    ax=f.add_axes([.588,.118,.365,.238])
    ns=['B0','C0','D0','R0']
    ax.set_xlim(-1.43,4.33)
    ax.set_ylim(-.5,3.5)
    ax.axvline(0,color=grey,lw=.85)
    for j,n in enumerate(ns):
        y=3-j
        a,b=h[n,X0],h[n,X1]
        ax.plot([a,b],[y,y],lw=3,color='#BED0DC',zorder=-1)
        for v,c,offset,align in [(a,teal,.12,'left'),(b,plum,-.12,'right')]:
            ax.scatter(v,y,color=c,s=59,zorder=4)
            ax.text(v+offset,y,f'{v:+.3f}',va='center',ha=align,color=c,fontsize=10.5,weight='bold')
    ax.spines['bottom'].set_visible(False)
    ax.set_yticks([3,2,1,0],labels=ns)
    ax.set_xticks([])
    line(f,.093)
    label(f,.04,.05,'下图单位均为 mm/周期。强场与弱场的均方根为 23.717、8.679 mT。球磁场随位置变化，弱场按固定参考点匹配。',10.2,note)
    f.savefig(P/'drive.png',dpi=160)
    plt.close(f)

def sampling():
    t=rows(P/'sampling.csv')
    x=np.array([float(z['offset_ms']) for z in t])
    diff=np.array([float(z['delta']) for z in t])*1e5
    data=rows(P/'dense_summary.csv')
    def pct(k):return 100.*(float(data[1][k])/float(data[0][k])-1.)
    f=start((13.4,7.2),'同一条承载曲线，取样时刻会改变结论',
       '原均匀场，周期 120 ms，场强渐增。保持求解步长 0.024 ms，重新读取末四周期。修正件减去 019 A，负值代表弱承载改善。','取样复核   /   02')
    label(f,.04,.799,'末周期局部放大',13,ink,True)
    label(f,.04,.748,'圆点为原来每 3 ms 取一次的读数，实线为逐步记录',10.3,note)
    ax=f.add_axes([.089,.328,.355,.337])
    ax.set_axisbelow(True)
    ax.grid(axis='y',color=grid,lw=.75)
    for n,color,tag in [('A',grey,'019 A'),('P',blue,'修正件')]:
        with np.load(P/'dense'/(n+'-U120R.npz')) as w:
            u=w['support2Tto8T'][-5000:]
        times=np.arange(len(u))*.024
        ax.plot(times,u,color=color,lw=2,label=tag)
        ax.scatter(times[::125],u[::125],color=color,s=45,edgecolor='white',linewidth=.7,zorder=3)
    ax.set_xlim(27,37.7)
    ax.set_ylim(0,.195)
    ax.set_xticks([27,30,33,36])
    ax.set_yticks([0,.05,.10,.15])
    ax.axhline(.1,color=plum,lw=1,ls='--')
    ax.text(35.1,.107,'10% 自重',fontsize=9.5,color=plum,ha='right')
    ax.set_ylabel('总支持力 / 自重')
    ax.set_xlabel('距本周期起点  /  ms')
    ax.legend(loc='upper center',ncol=2,frameon=False,fontsize=10)
    label(f,.523,.799,'在 3 ms 内逐步平移取样时刻',13,ink,True)
    label(f,.523,.748,'125 种偏移来自同一条轨迹，不能视为 125 次独立试验',10.3,note)
    ax=f.add_axes([.59,.328,.352,.337])
    ax.set_axisbelow(True)
    ax.grid(axis='y',color=grid,lw=.75)
    ax.axhline(0,color=grey,lw=.85)
    ax.fill_between(x,0,diff,where=diff>0,interpolate=True,color='#F4D9E2')
    ax.fill_between(x,0,diff,where=diff<0,interpolate=True,color='#D1EBE8')
    ax.plot(x,diff,color=ink,lw=2)
    ax.scatter(0,diff[0],s=48,color=teal,zorder=5)
    ax.axhline(diff.mean(),color=plum,ls='--',lw=1.5)
    ax.text(2.94,diff.mean()+.06*(diff.max()-diff.min()),'逐步均值',color=plum,ha='right',fontsize=9.5)
    ax.set_xlim(-.04,3.)
    ax.set_xlabel('相对原取样时刻的偏移  /  ms')
    ax.set_ylabel('弱承载分数变化  /  $10^{-5}$')
    for tx,key,desc,col in [(.04,'weak_3ms','原取样',teal),(.342,'weak_dense','逐步记录',plum)]:
        label(f,tx,.161,desc,11,note)
        label(f,tx+.09,.161,f'{pct(key):+.2f}%',17,col,True)
    label(f,.655,.161,f'{(diff<0).sum()} / 125 种偏移显示改善',13,ink,True)
    line(f,.103)
    label(f,.04,.058,'分数取低于 10% 自重的支持力缺口平方均值。对比只改变读数时刻，未调整接触、材料、形状或驱动。',10.3,note)
    f.savefig(P/'sampling.png',dpi=160)
    plt.close(f)

if __name__=='__main__':
    flow()
    sampling()
