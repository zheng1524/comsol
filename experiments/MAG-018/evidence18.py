"""Figures from audited, signed COMSOL histories. No solver calls."""
from art18 import *
def paths(n):
    f=OUT/'traces'/(n+'.csv');m=read(OUT/'metrics'/(n+'.json'))
    assert m['solved'] and sha(f)==m['trace_sha']
    return np.genfromtxt(f,names=True,delimiter=',')
def cached(stem,labels):
    data=OUT/'panels';data.mkdir(exist_ok=True)
    f=data/(stem+'.json')
    x=dict(inputs=labels,program=sha(Path(__file__)),style=sha(BASE/'art18.py'))
    if f.exists() and read(f)==x and all((PIC/(stem+'.'+e)).is_file() for e in ('png','pdf','svg')):return None
    return lambda:put(f,x)
def screen_figure(metrics):
    use=[n for n in ('L00','L05','L02','L01') if n in metrics and metrics[n].get('solved')]
    if not {'L01','L02'}<=set(use):return []
    name='04_field'
    save=cached(name,[metrics[n]['trace_sha'] for n in use])
    colors=dict(L00=INK,L05=TEAL,L02=BLUE,L01=RED)
    summary=[]
    for n in use:
        m=metrics[n];r=m['rig']
        assert (r['x'],r['z'],r['T'],r['boot'],m['root'])==(50,0,150,'P','A')
        v=paths(n)
        for j in [0,1]:
            u=v[300+150*j:451+150*j];w=u['N_by_W'];i=w.argmax()
            summary.append(dict(case=n,height_mm=r['h'],cycle=j+1,peak_ms_in_cycle=int(i),
                peak=float(w[i]),samples_gt9=int((w>9).sum()),X_at_peak=u['bx'][i]-u['bx'][0],
                stride_x=u['bx'][-1]-u['bx'][0],stride_z=u['bz'][-1]-u['bz'][0],
                peak_to_end_loss=u['bx'].max()-u['bx'][-1],yaw_deg=u['yaw'][-1]))
    savecsv(OUT/'cycle_check.csv',summary)
    if save:
        f=plate('磁铁靠近后，净位移与接触载荷如何变化','同一 019 A 初形，球心仅改变高度。每列为一次独立的两周期驱动，预加载的 300 ms 已扣除。',4,'COMSOL   /   L')
        width=.84/len(use)
        for k,n in enumerate(use):
            q=metrics[n];h=q['rig']['h']
            col=colors[n];t=paths(n)[300:];x=t['ms']-300
            x0=.093+width*k
            label(f,x0,.807,f'h = {h} mm',13.3,col,1)
            label(f,x0+width-.036,.807,n,10,NOTE,0,'right')
            for j,(a,key,title) in enumerate([(.584,'bx','机体 X   /   mm'),(.372,'bz','机体 Z   /   mm'),(.16,'N_by_W','法向载荷   /   自重')]):
                ax=f.add_axes([x0,a,width-.036,.157]);decorate(ax)
                y=t[key]-(t[key][0] if j!=2 else 0.)
                ax.axvspan(150,300,fc='#f1f6f8',lw=0)
                ax.axhline([0,0,9][j],c=RED if j==2 else NOTE,lw=.8,ls=(0,(3,3)))
                ax.plot(x,y,c=col,lw=1.65)
                ax.set_xticks([0,150,300]);ax.set_xlim(0,300);ax.tick_params(labelsize=8.2)
                if j==2:
                    ax.set_ylim(0,max(28,max(y)*1.18));ax.set_yticks([0,9,18,27])
                    ind=y.argmax();ax.scatter(x[ind],y[ind],c=col,s=22,zorder=4)
                    ax.set_xlabel('驱动时间  /  ms',fontsize=9)
                else:
                    ax.margins(y=.18)
                    ax.scatter([150,300],y[[150,300]],c=col,s=22,zorder=4,clip_on=False)
                    ax.locator_params(axis='y',nbins=4)
                if not k:ax.set_ylabel(title,fontsize=9.7)
                mark=(f'周期末 {y[-1]:+.3f}' if j<2 else f'峰值 {max(y):.2f} 倍')
                ax.set_title(mark,fontsize=9.3,loc='left',pad=4,color=col)
        foot(f,'灰底为第二周期。位移纵轴各列独立标度，圆点标出周期末。红色虚线为 9 倍自重的探索筛选线。','MAG-018    ·    16 × 6 × 5')
        export(f,name);save()
    return ['','![球心高度与接触](figures/04_field.png)','',
        '同横向位置与同频率的比较见[周期明细](results/cycle_check.csv)。65 mm 时两周期机体纵向位移分别为 2.2715 和 9.0479 mm，机体 Z 由正转负。最大载荷在第二周期第 8 ms，此时仅前进 0.2333 mm。75 mm 时两周期的横向位移都为正，但周期末纵向回缩明显。两例均超过预先设定的冲击筛选线，不能据此证明持续推进，也不能由时间先后推定冲击是唯一原因。']
def history_graph(legacy):
    name='05_radius'
    saved=cached(name,[sha(OUT/'legacy_radius.csv')])
    if not saved:return
    f=plate('信赖域长度翻倍，实际形变量增加了多少','017E 原网格对照。每组以同一亲本为基准，比较沿同一方向的两次联合改形和转角。两组的纵轴与横轴各自独立。',5,'COMSOL   /   H')
    for k,(c,b) in enumerate([(BLUE,'G'),(TEAL,'H')]):
        x=.084+.478*k
        d=legacy[k*2:k*2+2]
        a,v=d
        label(f,x,.790,b+' 组     '+a['name']+'  →  '+v['name'],13.7,c,1)
        ax=f.add_axes([x,.315,.372,.402]);decorate(ax)
        X=[0]+[p['rms_um'] for p in d];Y=[0]+[p['deltaD_um'] for p in d]
        ax.set_xlim(0,1.2*X[-1]);ax.set_ylim(0,1.25*Y[-1])
        ax.set_ylabel('净步长增量   /   μm 每周期');ax.set_xlabel('三表面 RMS 位移   /   μm',labelpad=9)
        ax.plot(X,Y,lw=1.4,c=c,ls=(0,(3,2)))
        ax.scatter(X,Y,s=62,c=c,edgecolor='white',lw=1,clip_on=False,zorder=4)
        ax.text(.025,.065,'亲本',color=NOTE,transform=ax.transAxes,fontsize=9.5)
        for j,r in enumerate(d):
            ax.annotate(f"{X[j+1]:.2f} μm   /   +{Y[j+1]:.3f}",(X[j+1],Y[j+1]),xytext=(-4,12),textcoords='offset points',ha='center',fontsize=10.4,c=c,weight='bold')
        label(f,x,.172,'形变量  ×'+f"{X[2]/X[1]:.2f}      步长增量  ×{Y[2]/Y[1]:.2f}",14,c,1)
        label(f,x,.121,'大步后六周期净位移仍为 '+f"{v['net6']:+.3f} mm",10,NOTE)
    foot(f,'虚线连接已测点，仅用于阅读。充磁角也在变化，不能由此得出纯改形增益。','017E    ·    各组六周期均值')
    export(f,name);saved()

def deformation_figure(metrics,table):
    if not all((OUT/'deformation'/(n+'.csv')).exists() for n in ('L01','L02')):return []
    name='09_deformation'
    save=cached(name,[sha(OUT/'deformation'/(n+'.json')) for n in ('L01','L02')])
    if save:
        f=plate('形变峰值接近，两个周期的步长却相差近四倍','同一设计、同一球心位置的相邻周期分开对齐。各周期起点置零，形变量已扣除整体平移与转动。',9,'COMSOL   /   L')
        for j,(n,x) in enumerate(zip(['L01','L02'],[.09,.562])):
            c=metrics[n]
            v=np.genfromtxt(OUT/'deformation'/(n+'.csv'),names=True,delimiter=',')
            rs=[u for u in table if u['case']==n]
            assert len(rs)==2
            t=paths(n)
            label(f,x,.802,f"{n}     球心距地 {c['rig']['h']} mm",13,INK,1)
            y0,y1=[b['bend_peak'] for b in rs]
            gain=rs[1]['body_X']/rs[0]['body_X']
            label(f,x,.752,f'形变峰值变化 {(y1/y0-1)*100:+.1f}%     净步长 ×{gain:.2f}',11,NOTE)
            for k,y in enumerate([.511,.202]):
                ax=f.add_axes([x,y,.382,.190 if not k else .23]);decorate(ax)
                ax.set_xlim(0,150);ax.set_xticks(range(0,151,30))
                ax.set_ylabel('非刚性形变   /   mm' if not k else '机体 X 位移   /   mm')
                if k:ax.set_xlabel('周期内时间   /   ms',labelpad=6)
                ax.axhline(0,lw=.75,c=NOTE)
                for i,col in enumerate([BLUE,RED]):
                    start=(2+i)*150
                    data=np.r_[v['from_cycle_mm'][start:start+150],rs[i]['bend_end']] if k==0 else t['bx'][start:start+151]-t['bx'][start]
                    ax.plot(np.arange(151),data,lw=1.9,c=col,ls=(0,(4,2)) if i==0 else '-',label='第 '+str(i+1)+' 周期')
                    idx=int(np.argmax(data)) if not k else 150
                    ax.scatter(idx,data[idx],color=col,s=25,zorder=4,clip_on=False)
                    if k:
                        ax.annotate(f"{data[-1]:+.3f}",(150,data[-1]),xytext=(-7,9 if j==0 else (-14 if i==0 else 8)),textcoords='offset points',ha='right',color=col,weight='bold',fontsize=10,bbox=dict(fc='white',ec='none',alpha=.86,pad=.6))
                ax.margins(y=.19 if not k else .25)
                if not k:ax.legend(loc='upper left',frameon=False,fontsize=9)
        foot(f,'蓝色虚线与红色实线表示第一、二周期。两组均超过冲击筛选线，不能据此预测稳定步长。','MAG-018   ·   动态形变')
        export(f,name);save()
    return ['','![动态形变与步长的相位对照](figures/09_deformation.png)','',
        '65 mm 时，形变峰值增幅约 1.5%，第二周期步长是第一周期的 3.98 倍。75 mm 时，形变峰值下降约 12.4%，净步长仍增加。形变幅度单独不能解释这两次变化。']
