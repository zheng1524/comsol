"""Phase and event comparisons using physical material markers and exported nodes."""
from paths_e import *
from shape_e import m,style,plt,INK,GREY,RED,BLUE,GREEN,GOLD,blank
from metrics_e import unpack,metrics,_markers
from selection_e import time_of
from scipy.spatial import ConvexHull

def trace(name):return np.genfromtxt(S/'traces'/(name+'.csv'),delimiter=',',names=True)
def folder(ch):
    out=S/'views'/ch
    out.mkdir(exist_ok=True,parents=True)
    return out
def decorate(ax,interval,marks=False):
    ax.grid(axis='y',color='#c8d5dc',lw=.55,alpha=.8)
    ax.tick_params(length=0,labelsize=8,pad=4)
    ax.set_xlim(*interval)
    if interval[1]-interval[0]>=900:
        ax.set_xticks(np.arange(300,1201,150))
        for k in (450,750,1050):ax.axvspan(k,k+150,color='#ecf2f6',alpha=.7,zorder=-4)
        if marks:ax.axvspan(0,300,color='#e6e4db',alpha=.75,zorder=-3)
    ax.margins(y=.12)
def line(ax,sig,field,color,label,lw=1.35,ls='-',win=(0,1200)):
    sel=slice(win[0],win[1]+1)
    ax.plot(sig['ms'][sel],sig[field][sel],color=color,lw=lw,ls=ls,label=label)
def progress(ch,names):
    style();out=folder(ch)
    fig=plt.figure(figsize=(12.8,8.0))
    fig.text(.042,.937,f'{ch}    /    六圈位移与回退',size=18,weight='bold')
    fig.text(.042,.893,'以开转时的整机质心为零点，保留首圈起步。回退量为圈内各相邻毫秒负位移的绝对值之和。',size=10,color=GREY)
    grid=fig.add_gridspec(2,2,left=.078,right=.965,top=.80,bottom=.095,wspace=.2,hspace=.40,height_ratios=[1.45,1.])
    ax=fig.add_subplot(grid[0,:]);b=fig.add_subplot(grid[1,0]);c=fig.add_subplot(grid[1,1])
    palette=[INK,BLUE,GOLD,GREEN,RED];width=.8/len(names)
    for i,name in enumerate(names):
        z=metrics(name);q=trace(name)
        clr=palette[i%5]
        line(ax,q,'dx_since_300_mm',clr,name+f"    {z['S6_mm']:+.4f} mm",lw=1.25,win=(300,1200))
        pts=np.arange(300,1201,150)
        ax.scatter(pts,q['dx_since_300_mm'][pts],s=15,lw=.55,edgecolor='white',color=clr,zorder=4,clip_on=False)
        xc=np.arange(1,7)+(i-(len(names)-1)*.5)*width
        b.bar(xc,z['dx'],width*.91,color=clr);c.bar(xc,z['back'],width*.91,color=clr)
    decorate(ax,[300,1200])
    ax.set_ylabel('累计推进  /  mm');ax.set_xlabel('绝对时间  /  ms')
    ax.legend(loc='lower left',ncol=min(4,len(names)),fontsize=9,bbox_to_anchor=(-.02,1.),frameon=False)
    for ax,t in [(b,'每圈净位移  /  mm'),(c,'每圈回退量  /  mm')]:
        ax.set_title(t,loc='left',fontsize=11);ax.axhline(0,color=GREY,lw=.65)
        ax.set_xlabel('圈次');decorate(ax,[.45,6.55])
    fig.savefig(out/'distance.png',dpi=140);plt.close(fig)
def track(name,times):
    # Interpolate only in space on the original element, never interpolate time.
    g,_,_,u=unpack(name,True)
    d,a,r=m.restore(name)
    P=[g['shell_markers_mm'],m.edge(a[1]),m.edge(a[2]),g['pcb_markers_mm'],g['battery_markers_mm']]
    mat=[_markers(g,p,u) for p in P]
    return {t:[v(t,t+1)[0] for v in mat] for t in sorted(set(times))}
def draw(ax,pts,front,lim,other=None):
    proj=(lambda p:np.c_[-p[:,2],p[:,1]]) if front else (lambda p:p[:,:2])
    sh=proj(pts[0])
    if other is not None:
        o=proj(other[0])
        ax.scatter(o[:,0],o[:,1],s=.29,alpha=.17,lw=0,c=RED)
    ax.scatter(sh[:,0],sh[:,1],s=.26 if front else .18,lw=0,alpha=.095,c=INK)
    for p,col in zip(pts[1:],[GREEN,GOLD,BLUE,GREY]):
        w=proj(p);h=ConvexHull(w);z=w[h.vertices]
        ax.fill(z[:,0],z[:,1],fc=col,alpha=.36 if front else .55,lw=0)
        if front and col==BLUE:ax.plot(*np.vstack([z,z[:1]]).T,color=col,lw=1.15)
    ax.axhline(0,lw=.85,color=GREY)
    ax.set(xlim=lim[:2],ylim=lim[2:]);blank(ax)
def bounds(data,front=False):
    p=[a[0] for z in data for a in z.values()]
    k=2 if front else 0
    lim=min(b[:,k].min() for b in p)-1,max(b[:,k].max() for b in p)+1
    if front:lim=-lim[1],-lim[0]
    return [*lim,min(-1.,min(b[:,1].min() for b in p)-1),max(b[:,1].max() for b in p)+2]
def phase(ch,a,b):
    style();out=folder(ch)
    times=[k+t for k in (300,1050) for t in (0,37,75,112,150)]
    data=[track(name,times) for name in [a,b]]
    scope=bounds(data)
    fig=plt.figure(figsize=(13.4,8.7))
    fig.text(.033,.937,f'{ch}    /    首圈与末圈的同相位运动',size=18,weight='bold')
    fig.text(.033,.892,'侧视  XY    ·    原始节点位移，比例 1 倍    ·    绿、黄为两芯，蓝为 PCB，灰为电池    ·    每帧对准同一地面与全局坐标',size=10,color=GREY)
    for k,t in enumerate(times[:5]):
        fig.text(.207+k*.173,.827,f'顺时针  {(t-300)*2.4:.1f}°',ha='center',weight='bold',size=10)
    for row in range(4):
        i=row%2
        y=.691-row*.178
        name=[a,b][i];s=trace(name)
        fig.text(.028,y+.047,f"第 {1 if row<2 else 6} 圈",color=GREY,size=9)
        fig.text(.028,y+.011,name,color=[INK,GREEN][i],weight='bold',size=11)
        for j in range(5):
            t=times[j+(5 if row>=2 else 0)]
            x=.207+j*.173
            ax=fig.add_axes([x-.081,y-.007,.164,.115])
            draw(ax,data[i][t],False,scope)
            fig.text(x,y-.013,f"{t} ms   |   {s['dx_since_300_mm'][t]:+.3f} mm",ha='center',size=8)
            fig.text(x,y-.042,f"N/W  {s['N_over_W'][t]:.2f}     侧倾  {s['roll_deg'][t]:+.3f}°",ha='center',size=8,color=GREY)
    fig.text(.033,.045,'每帧标注绝对时刻和相对 300 ms 的累计推进。采样间隔 1 ms，取最近可用相位。内部件为材料标记点的投影包络。',size=9,color=GREY)
    fig.savefig(out/'phase.png',dpi=143);plt.close(fig)
def hazard(v,key):
    if key=='tilt':return int(v['roll_at'])
    if key=='loaded_transfer' and v['loaded_shift_mm']<=0:key='impact_peak'
    t=time_of(v,key)
    return t if isinstance(t,int) else int(v['peak_ms'])
def event_win(v,key):
    t=hazard(v,key);i,j=t,t
    if key=='tilt':
        for a,b in v['over_tilt_spans']:
            if a<=t<=b:i,j=a,b
    elif key=='impact_rise':i=v['rise_start_ms']
    else:
        for e in v['events']:
            if e['first_ms']<=t<=e['last_ms']:i,j=e['first_ms'],e['last_ms']
    return max(0,i-15),min(1200,j+15)
def hazard_page(a,b,key,suffix=''):
    style();out=folder('S');old,new=metrics(a),metrics(b)
    traces=[trace(x) for x in (a,b)]
    centers=[hazard(v,key) for v in (old,new)]
    windows=[event_win(v,key) for v in (old,new)]
    times=sorted(set(t for t0 in centers for t in (max(0,t0-12),t0,min(1200,t0+12))))
    data=[track(k,times) for k in (a,b)]
    scope=[bounds(data,front=True),bounds(data)]
    fig=plt.figure(figsize=(13.4,12.4))
    fig.text(.04,.95,f'S    /    {a}  →  {b}      危险时段复查',size=17,weight='bold')
    fig.text(.04,.916,'实线为本次结果，虚线为参照。所有时刻均为绝对 ms，灰色为预载，浅蓝色为偶数圈。窗口确定后两组使用完全相同的时间轴。',size=9,color=GREY)
    grid=fig.add_gridspec(6,3,left=.072,right=.973,bottom=.326,top=.848,wspace=.24,hspace=.41,width_ratios=[1.7,1.,1.])
    fields=['roll_deg','Z_mm','cop_ref_mm','N_over_W','positive_rise_W','dx_since_300_mm']
    labels=['侧倾 / °','横移 / mm','承重 X / mm','法向 / 自重','增载 / 自重','推进 / mm']
    bounds_v=[[-12,12],[-2,2],[],[3],[2],[]]
    for k in range(3):
        win=(0,1200) if k==0 else windows[k-1]
        for i,f in enumerate(fields):
            ax=fig.add_subplot(grid[i,k])
            for j,q in enumerate(traces):
                if f=='Z_mm':
                    q=q.copy();q[f]-=q[f][300]
                line(ax,q,f,[INK,RED][j],[a,b][j],lw=[1.4,1.05][j],ls=['--','-'][j],win=win)
            decorate(ax,win,k==0)
            if k:
                ax.axvline(centers[k-1],color=GREY,lw=.7,ls=':')
            if i==0:
                title=['全程  0–1200 ms',f'原最坏  {centers[0]} ms',f'本次最坏  {centers[1]} ms'][k]
                ax.set_title(title,fontsize=11,loc='left')
            if k==0:ax.set_ylabel(labels[i],size=8)
            if i==2:ax.set_ylim(-3,103)
            lo,hi=ax.get_ylim()
            for y in bounds_v[i]:
                if lo<=y<=hi:
                    start=max(win[0],0 if i==0 else 300)
                    if start<win[1]:ax.hlines(y,start,win[1],color=GOLD,ls=':',lw=1.)
            ax.ticklabel_format(axis='y',useOffset=False,style='plain')
    fig.text(.04,.277,f'窗口依据  {key}    /    正视（沿 −X）与侧视（XY）    /    蓝线为 PCB，位移及角度均未放大',weight='bold',size=11)
    for j,c0 in enumerate(centers):
        for k,t in enumerate([max(0,c0-12),c0,min(1200,c0+12)]):
            x=.138+j*.434+k*.14
            fig.text(x+.062,.25,f'{t} ms',ha='center',color=GREY,size=8)
            for i,n in enumerate((a,b)):
                y=.164-i*.105
                if k==0 and j==0:fig.text(.035,y+.028,n,size=10,weight='bold',color=[INK,RED][i])
                for u in range(2):
                    ax=fig.add_axes([x,y+.041-u*.049,.125,.041 if not u else .047])
                    draw(ax,data[i][t],u==0,scope[u])
                fig.text(x+.062,y-.021,f"{traces[i]['roll_deg'][t]:+.4f}°",size=7,ha='center',color=GREY)
    fig.text(.04,.009,'正视图中 X 向部件会重叠。左三帧为原最坏窗，右三帧为新最坏窗。极低承载时承重位置留空。横移图以 300 ms 为零，判据另含 600 ms 基准。',size=8,color=GREY)
    fig.savefig(out/(b+'_window'+suffix+'.png'),dpi=134);plt.close(fig)
def show_chain(ch,names,key=None):
    progress(ch,names);phase(ch,names[0],names[-1])
    if ch=='S':
        for n in names[1:] or names:hazard_page(names[0],n,key)
        if key!='tilt':hazard_page(names[0],names[-1],'tilt','_roll')
if __name__=='__main__':
    ch=sys.argv[1]
    if ch=='BC':show_chain(ch,['B0','C0'])
    else:
        v=load_json(S/'lineage'/(ch+'.json'))
        show_chain(ch,[v['root']]+v['accepted'],v['focus'])
