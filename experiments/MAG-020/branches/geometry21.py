"""True-size K1 reference surfaces coloured by signed displacement. No magnification."""
from read21 import *
from shape20 import a,plt,label,INK,NOTE,TEAL,BLUE,Line2D
from art18 import RED
PIC=HERE/'figures';PIC.mkdir(exist_ok=True)
def plot(key,ns):
    first=key=='firstpair'
    if first:
        rows=[('G0p','正扰动',TEAL),('G0m','负扰动',RED)]
        title='K1    约 36 μm 的改形，四圈能差多少？'
        sub='前后支撑面与两块磁芯联动，材料用量不变。以下为同一方向的正负测量，尚未作为分支更新。'
    else:
        rows=[(ns[b],b+'  '+name,c) for b,name,c in zip('ABC',['前进','左移','稳板'],[BLUE,RED,TEAL])]
        title='K1    第 '+key[-1]+' 轮保留设计相对初形的几何变化'
        sub='三支从同一初形出发。名称表示目标。右图为相同四圈的正算，保留初形时位移云图为零。'
    f=a.plate(title,sub,1,'单机    /    COMSOL 粗网格')
    a.CENTER=np.array([50.,6.5,0.])
    label(f,.045,.803,'外壳底面',13,INK,1)
    label(f,.315,.803,'双芯表面',13,INK,1)
    label(f,.648,.803,'累计向前位移   /   mm',13,INK,1)
    box=f.add_axes([.665,.30,.28,.415]);a.decorate(box)
    for n,col in [('LC',NOTE)]+[(n,c) for n,_,c in rows]:
        t,T,_,_=raw(n)
        dt=(t['ms']-2*T)/T
        xx=t['X']-t['X'][0]
        box.plot(dt,xx,color=col,lw=1.7 if n!='LC' else 1.4)
        box.scatter(dt[::T],xx[::T],s=22,ec='white',lw=.55,color=col,zorder=4)
    box.set(xlim=(-.055,4.055),xticks=range(5),xlabel='驱动圈数')
    box.grid(axis='x',color='#e3ebf1',lw=.65)
    label(f,.64,.205,f"初形 LC    {summary('LC')['full']['X']:.2f} mm",11,NOTE,1)
    label(f,.64,.153,'每毫秒取样，圆点为各圈端点。',10.2,NOTE)
    lim=120 if first else max(120,50*int(np.ceil(max([0.]+[spec(n)['geometry']['total']['peak_um'] for n,_,_ in rows if n!='LC'])/50)))
    for j,(n,txt,col) in enumerate(rows):
        yy=(.724-.282*j) if first else (.738-.198*j)
        x=summary(n)['full']['X']
        rms=0 if n=='LC' else spec(n)['geometry']['total']['rms_um']
        label(f,.045,yy,f'{txt}   {n}',11.1,col,1)
        label(f,.208,yy,f'RMS {rms:.1f} μm',10.3,NOTE)
        label(f,.400,yy,f'前进 {x:.2f} mm',10.9,col,1)
        trial=shape(coords(n))[0]
        for k,parts in enumerate([(0,),(1,2)]):
            ax=f.add_axes([.039+.268*k,yy-(.221 if first else .171),.259,.19 if first else .15])
            a.robot(ax,ORIG,None,parts,change=trial,bot=not k,limit=lim)
            ax.set(xlim=(-41,41),ylim=(-15.8,15.8))
    label(f,.045,.133,'向内缩',9.7,BLUE,1)
    a.key(f,.137,.132,.307,lim)
    label(f,.465,.133,'向外扩',9.7,RED,1)
    a.foot(f,'颜色为相对初形表面的带符号距离（μm），色阶作反双曲正弦变换。几何显示保持真实比例。','初形坐标    /    +X 向右')
    f.savefig(PIC/(key+'.png'),dpi=210);plt.close(f)
if __name__=='__main__':
    if all(solved(n) for n in ('G0p','G0m')) and not (PIC/'firstpair.png').exists():plot('firstpair',None)
    for j in (1,2,3):
        key='round'+str(j)
        marker=DATA/(key+'.json')
        if marker.is_file() and not (PIC/(key+'.png')).exists():plot(key,read(marker)['parents'])
