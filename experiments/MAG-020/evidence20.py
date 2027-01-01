"""Plots on a common physical time or a labelled normalized-cycle axis."""
from shape20 import a,plt,label,INK,GRID,NOTE,TEAL,BLUE,PUR,save,Line2D
from measure20 import metrics,support,record,np,read,OUT
import sys
def panel(f,left,bot,width,height,title,num,unit):
    label(f,left-.024,bot+height+.062,chr(65+num),13.1,TEAL,1)
    label(f,left+.008,bot+height+.062,title,12.4,INK,1)
    label(f,left+width,bot+height+.062,unit,10.3,NOTE,0,'right')
    ax=f.add_axes([left,bot,width,height])
    a.decorate(ax)
    return ax
def plot(names,title,sub,foot,filename):
    f=a.plate(title,sub,2,'MAG-020   /   运动复核')
    cases=[support(n) for n in names]
    cols=[NOTE,TEAL,BLUE]
    N=min((len(t)-1)//T for t,T,m,u in cases)
    for j,((t,T,m,u),c) in enumerate(zip(cases,cols)):
        x=.072+.31*j
        f.add_artist(Line2D([x,x+.025],[.80,.80],transform=f.transFigure,lw=4,color=c))
        name=m['root']
        info=f"{name}    {m['level']}   /   深 {m['rig']['h']} mm   /   {T} ms"
        label(f,x+.039,.80,info,10.4,c,1)
    ax,bx,cx,dx=[panel(f,.085+j%2*.47,.505-(j//2)*.349,.383,.18,tit,j,unit)
                 for j,(tit,unit) in enumerate([('每圈净前进','mm'),('质心高度','mm'),('总支撑力 / 自重','倍'),('PCB 法线偏离竖直','°')])]
    k=np.arange(1,N+1)
    bw=.77/len(cases)
    for j,((t,T,m,u),c) in enumerate(zip(cases,cols)):
        win=slice(0,N*T+1)
        x=t['X'][win];yaw=t['yaw'][win];Nw=t['N_by_W'][win]
        z=t['Y'][win];b=np.rad2deg(np.arccos(u['nz'][win].clip(-1,1)))
        vals=np.diff(x[::T]);idx=k+bw*(j-.5*(len(cases)-1))
        ax.bar(idx,vals,color=c,width=bw*.89)
        for loc,h in zip(idx,vals):
            ax.annotate(f'{h:.1f}',xy=(loc,h),xytext=(0,3 if h>=0 else -3),textcoords='offset points',
                 ha='center',va='bottom' if h>=0 else 'top',c=c,size=9.,weight='bold')
        for q,v in ((bx,z),(cx,Nw),(dx,b)):
            q.plot(np.arange(len(v))/T,v,c=c,lw=1.25,alpha=.9)
    ax.set(xticks=k,xlim=(.47,N+.53));ax.axhline(0,color=NOTE,lw=.6)
    lo,hi=ax.get_ylim()
    ax.set_ylim(lo-.15*(hi-lo) if lo<0 else 0,hi+.20*(hi-lo))
    for q in (bx,cx,dx):
        q.set(xticks=range(0,N+1),xlim=(0,N))
        q.grid(axis='x',color=GRID,lw=.5)
        q.set_ylim(bottom=0)
    a.foot(f,foot,'横轴为驱动圈数    /    COMSOL 6.1')
    save(f,filename)
def matched():
    plot(['P04','L76'],'同一磁场下，换成两端支撑会怎样？',
         '粗网格 16 × 6 × 5。对齐两组都已记录的前两圈，保持磁源、周期、充磁方向与刚性部件布局一致。',
         '两组总质量相同。外壳、双芯几何和起始离地间隙有差异，不能把变化归给单一材料区。','02_matched')
def comparison(n):
    assert record(n)[2]['level']=='H'
    plot(['H0',n],'六圈原网格对照    步长、起伏与落地冲击',
         '原网格 32 × 6 × 8。每条曲线采用 1 ms 的实际记录，以各自的起转时刻为零点。按驱动圈数比较相同相位。',
         '构型和驱动均有变化。对照描述两种工作状态，不单独估计改形的因果效应。','03_six')
if __name__=='__main__':
    matched()
    if len(sys.argv)>1:comparison(sys.argv[1])
