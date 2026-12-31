"""Render the longitudinal coverage comparison from two completed COMSOL runs."""
from motion19 import board,trajectory,windows,readout,OUT,np,put
from evidence19 import plate,label,foot,export,Line2D,BLUE,RED,GRID,NOTE,INK,decorate
def intervals(x,progress):
    out=[]
    for v in sorted(x):
        lo=max(0.,v-.5);hi=min(progress,v+.5)
        if lo>=hi:continue
        if out and lo<=out[-1][1]:out[-1][1]=max(out[-1][1],hi)
        else:out.append([lo,hi])
    return out
def draw():
    data=[]
    for n in ('P01','P02'):
        t,T,m=trajectory(n);b=board(n)
        x=t['X']-t['X'][0];end=x[-1]
        w,good,lane,blur=windows(b)
        positions=w[good,0].mean(1)
        valid=intervals(positions,end)
        ranges={str(k):sum(hi-lo for lo,hi in intervals(positions,k)) for k in (8,15,20,30)}
        cov=sum(hi-lo for lo,hi in valid)
        assert abs(cov-readout(b,end)['coverage'])<1.e-8
        data.append(dict(name=n,root=m['root'],X=end,segments=valid,coverage=cov,
                         fraction=good.mean(),drive_pitch=max(abs(t['pitch'])),fixed_forward_strips_mm=ranges))
    put(OUT/'first_segments.json',data)
    d,e=data
    f=plate(f'B03 多走了 {e["X"]-d["X"]:.2f} mm，B05 的稳定覆盖多了 {d["coverage"]-e["coverage"]:.2f} mm',
        '相同磁向和驱动，240 ms 内前进与模拟读数的比较。参考平面距地 30 mm，各自以 PCB 起转位置为横坐标原点。',4,'MAG-019  /  两周期')
    label(f,.056,.795,'前进范围内，哪些位置至少能稳定采样一次？',13.4,INK,1)
    for x,c,l in [(.61,'#dbe4ec','质心前进范围'),(.79,BLUE,'稳定区段（按组着色）')]:
        f.add_artist(Line2D([x,x+.025],[.795,.795],transform=f.transFigure,lw=7,color=c))
        label(f,x+.036,.795,l,9.9,NOTE)
    bars=f.add_axes([.135,.55,.58,.194])
    bars.set(xlim=(0,15),ylim=(-.45,1.45),xticks=np.arange(0,16,3),yticks=[])
    bars.grid(axis='x',color=GRID,lw=.8);bars.set_axisbelow(True);bars.set_xlabel('纵向位置   /   mm')
    label(f,.763,.734,'稳定覆盖  /  质心前进',10.3,NOTE,1)
    for j,r in enumerate(data):
        c=[BLUE,RED][j];v=1-j
        label(f,.058,.691-.102*j,r['root'],13,c,1)
        bars.barh(v,r['X'],.46,color='#dbe4ec',edgecolor='none')
        for lo,hi in r['segments']:
            bars.barh(v,hi-lo,.46,left=lo,color=c,edgecolor='none')
        label(f,.763,.685-j*.102,f'{r["coverage"]:.2f}  /  {r["X"]:.2f}  mm',13.8,c,1)
    label(f,.056,.407,'同一段时间内，测量点随负载摆动来回移动',12.4,INK,1)
    for x,c,ls,l in [(.555,NOTE,'--','质心前进'),(.69,NOTE,'-','法线落点'),(.817,INK,'-','稳定窗口中心')]:
        f.add_artist(Line2D([x,x+.027],[.407,.407],transform=f.transFigure,lw=1.4 if x<.8 else 5,color=c,ls=ls))
        label(f,x+.038,.407,l,9.8,NOTE)
    for j,r in enumerate(data):
        n=r['name'];t,T,m=trajectory(n);b=board(n);c=[BLUE,RED][j]
        w,good,_,_=windows(b);x=t['X']-t['X'][0]
        ax=f.add_axes([.092+j*.469,.184,.372,.184])
        decorate(ax);a=b['x']-b['x'][0]+(30.-b['z'])*b['nx']/b['nz']
        ax.plot(b['dt'],x,c=NOTE,lw=1.6,ls='--')
        ax.plot(b['dt'],a,c=c,lw=1.4)
        ax.scatter(b['dt'][3:-3][good],w[good,0].mean(1),s=14,c=INK,zorder=5,lw=0)
        ax.axvline(T,color=GRID,lw=1)
        ax.set(xlim=(0,2*T),ylim=(-3.4,21.5),xticks=np.arange(0,241,60),yticks=[0,10,20],xlabel='起转时间   /   ms')
        if not j:ax.set_ylabel('纵向位置   /   mm')
        ax.text(.032,.83,r['root'],transform=ax.transAxes,color=c,weight='bold',fontsize=11)
    foot(f,'每个 6 ms 窗口允许扫动 0.25 mm。稳定区段按 1 mm 读数范围合并，超出前进范围和重复部分均不加分。','COMSOL  /  几何预测')
    export(f,'04_coverage')
if __name__=='__main__':draw()
