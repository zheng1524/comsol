"""Plot the actual trajectory (different coordinate scales), source command and lag change."""
from compare_drive import *
P=S/'source_motion'
def check():
    d=read(P/'trace.csv')
    protocol=load_json(P/'protocol.json')
    assert len(d)==protocol['end_ms']+1 and all(load_json(P/'audit.json')['checks'].values())
    assert np.allclose(d['ms'],np.arange(len(d)))
    assert np.allclose(d['source_mm'][300::300],protocol['source_boundaries_x_mm'])
    t=table(P/'blocks.csv')
    assert len(t)==7 and len(table(P/'turns.csv'))==14
    for r in t:
        a=int(r['start_ms']);b=int(r['end_ms'])
        assert b-a==300
        delta=d['X_mm'][b]-d['X_mm'][a]
        ds=d['source_mm'][b]-d['source_mm'][a]
        x=float(r['v_robot_mm_s']);v=float(r['v_source_mm_s'])
        assert abs(delta-.3*x)<1.e-7 and abs(ds-.3*v)<1e-7
        assert abs(delta+float(r['gross_back_mm'])-float(r['gross_positive_mm']))<1.e-7
        assert abs(ds-delta-float(r['source_minus_robot_change_mm']))<1.e-7
    return d,t
def plot():
    d,t=check();theme()
    fig=plt.figure(figsize=(12.0,8))
    fig.text(.045,.94,'磁源向前移动，G0 走了多远？',size=19,weight='bold')
    fig.text(.045,.895,'一次连续粗网格正算   /   每段两圈，阴影为平移，白底为停移   /   球磁始终以 400 rpm 旋转',color=MUTED,size=11)
    k=slice(300,None);time=d['ms'][k]
    dx=d['dx_since_300_mm'][k]
    ds=d['source_mm'][k]-d['source_mm'][300]
    for j in range(3):
        ax=fig.add_axes([.118,[.648,.335,.131][j],.825,[.161,.222,.123][j]])
        for i,r in enumerate(t):
            a=int(r['start_ms']);b=int(r['end_ms'])
            v=float(r['v_source_mm_s']);vr=float(r['v_robot_mm_s'])
            if v:ax.axvspan(a,b,fc='#e6f1fc',lw=0,zorder=-2)
            if not j:
                ax.text((a+b)/2,1.12,f'{v:g} mm/s' if v else '停移',va='bottom',ha='center',weight='bold',color=BLUE if v else MUTED,transform=ax.get_xaxis_transform())
            if j==2:
                col=GREEN if vr>=0 else RED
                ax.bar((a+b)/2,vr,width=178,color=col,zorder=3)
                ax.text((a+b)/2,vr,f'{vr:+.3f}',va='bottom' if vr>0 else 'top',ha='center',color=col,weight='bold',fontsize=10)
        ax.axhline(0,color=MUTED,lw=.7)
        if j==0:
            ax.plot(time,ds,color=BLUE,lw=2.2)
            ax.scatter(time[::300],ds[::300],color=BLUE,s=20,clip_on=False,zorder=4)
            ax.set_ylabel('磁源位置变化\nmm',rotation=0,ha='right',va='center')
            ax.set_title('A   磁源平移',loc='left',size=10,pad=33)
        elif j==1:
            ax.plot(time,dx,lw=1.5,color=INK)
            ax.plot(time[::150],dx[::150],color=RED,linestyle='--',lw=1.,marker='o',markersize=4,clip_on=False)
            ax.set_ylabel('整机质心位移\nmm',rotation=0,ha='right',va='center')
            ax.set_title('B   质心相对开转时的位置，虚线连接每个整圈的同相位点',loc='left',size=10,pad=9)
        else:
            ax.set_ylabel('质心速度\nmm/s',rotation=0,ha='right',va='center')
            ax.set_title('C   各段的有符号平均速度',loc='left',size=10,pad=8)
            lo=min(0,min(float(r['v_robot_mm_s']) for r in t))
            hi=max(0,max(float(r['v_robot_mm_s']) for r in t));span=max(hi-lo,.001)
            ax.set_ylim(lo-.32*span,hi+.32*span)
            ax.set_xlabel('绝对时间  /  ms')
        ax.set_xlim(300,time[-1]);ax.set_xticks(np.arange(300,len(d),300));ax.tick_params(length=2)
        if j<2:ax.set_xticklabels([])
    fig.text(.045,.027,'各图纵轴独立。位置、速度与之前的运动历史同时改变。相邻停移段供诊断使用，不能替代同一初始状态的独立对照。',size=9.5,color=MUTED)
    fig.savefig(P/'tracking.png',dpi=165);plt.close(fig)
if __name__=='__main__':plot()
