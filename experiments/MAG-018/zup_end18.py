"""Read-only COMSOL audits and Z-up comparison of the three high-grid records."""
from zup18 import *
from matplotlib.patches import FancyArrowPatch
from matplotlib.ticker import MultipleLocator
from matplotlib import patheffects as fx

NAMES=('V01','HA','HB')
TAGS=('共同初形','A   纵向目标','B   横向目标')
PENS=('#556b80',BLUE,'#b54b24')
THIN=[fx.withStroke(linewidth=2.6,foreground='white')]
def load_high():
    views=[audit(n) for n in NAMES]
    ref=read(OUT/'native'/'V01.json')['spec']
    for p,n,match in zip(views,NAMES,['C07','A01d','B03']):
        high=read(OUT/'native'/(n+'.json'))
        spec=high['spec'];m=read(OUT/'metrics'/(n+'.json'))
        low=read(OUT/'native'/(match+'.json'))['spec']
        assert all(spec[k]==ref[k] for k in ('pose','root','rig','level','step_ms','readout_ms','end_ms','driven','solver'))
        assert spec['hashes']==low['hashes'] and spec['driven']==6 and spec['readout_ms']==1 and spec['end_ms']==1440
        assert high['meta']['grid']==[32,6,8] and m['timing']['rc']==0 and m['solved']
        assert p.n==n and len(p.t)==1081
        # Also check original batch artefacts when running on the machine that solved the cases.
        w=TMP/'native'/n
        for f,key in [('Robot17.java','java_sha'),('batch.log','log_sha')]:
            if (w/f).is_file():assert sha(w/f)==m['timing'][key]
        if (w/'motion.npz').is_file():
            with np.load(w/'motion.npz') as raw:
                np.testing.assert_allclose(raw['cm'][360:],np.c_[p.t['X'],p.t['Y'],p.t['Z']],rtol=0,atol=1.e-8)
                r=raw['pcb'][360:,:,0]
                np.testing.assert_allclose(-np.degrees(np.arctan2(r[:,2],r[:,0])),p.psi,rtol=0,atol=1.e-8)
        d=np.c_[p.dx,p.dy,p.u,p.v]
        for key,sl in [('full',slice(None)),('score',slice(2,None)),('early',slice(0,2))]:
            np.testing.assert_allclose(d[sl],np.array(m[key]['cycles'])*[1,-1,1,-1],rtol=0,atol=2.e-8)
        p.m=m;p.dr=p.psi-p.psi[0];p.length=np.hypot(p.dx,p.dy)
        for j,row in enumerate(p.summary):
            sl=slice(j*T,(j+1)*T+1)
            row.update(peak_abs_roll_deg=max(abs(p.t['roll'][sl])),
                direction_world_deg=np.degrees(np.arctan2(p.dy[j],p.dx[j])),
                direction_body_deg=np.degrees(np.arctan2(p.v[j],p.u[j])),
                at_least_1_mm=bool(p.length[j]>=1))
    return views

def stats(q):
    savecsv(ROOT/'endpoints_cycles.csv',[r for p in q for r in p.summary])
    rows_out=[]
    for p in q:
        for start,stop in [(0,6),(0,2),(2,6)]:
            k=slice(start,stop)
            t=slice(start*T,stop*T+1)
            x,y,u,v=[w[k].sum() for w in (p.dx,p.dy,p.u,p.v)]
            steps=stop-start
            rows_out.append(dict(case=p.n,first=start+1,last=stop,cycles=steps,
                X_net_mm=x,Y_net_mm=y,world_net_mm=np.hypot(x,y),forward_sum_mm=u,left_sum_mm=v,
                forward_per_cycle_mm=u/steps,left_per_cycle_mm=v/steps,
                world_direction_deg=np.degrees(np.arctan2(y,x)),body_direction_deg=np.degrees(np.arctan2(v,u)),
                yaw_change_deg=p.psi[stop*T]-p.psi[start*T],peak_abs_heading_deg=max(abs(p.psi[t])),
                peak_abs_roll_deg=max(abs(p.t['roll'][t])),peak_normal_by_weight=max(p.t['N_by_W'][t]),
                cycles_at_least_1_mm=int((p.length[k]>=1).sum()),forward_to_X_mm=p.longx[k].sum(),
                left_to_X_mm=p.sidex[k].sum(),positive_X_cycles=int((p.dx[k]>0).sum())))
    savecsv(ROOT/'endpoints_windows.csv',rows_out)
    for a in rows_out:
        if a['cycles']==6:print(a['case'],a['X_net_mm'],a['Y_net_mm'],a['left_sum_mm'],a['yaw_change_deg'])
    print('A: reductions, yaw / world Y',1-q[1].dr[-1]/q[0].dr[-1],1-q[1].y[-1]/q[0].y[-1])
    print('B: gain in lateral travel, X from lateral projection',sum(q[2].v)/sum(q[0].v)-1,sum(q[2].sidex)/sum(q[2].dx))

def stamps(f,y=.805):
    for j,(name,c,p) in enumerate(zip(TAGS,PENS,NAMES)):
        x=.058+.176*j
        f.add_artist(Line2D([x,x+.022],[y,y],lw=2.7,solid_capstyle='round',color=c,transform=f.transFigure))
        label(f,x+.033,y,name+'   '+p,10.5,c,1)

def track(ax,p,c,wide=True):
    ax.plot(p.x,p.y,c=c,lw=1.72 if wide else 1.55,solid_capstyle='round')
    ax.plot(p.x[T::T],p.y[T::T],'o',ms=5.3,mfc=c,mec='white',mew=1.0,zorder=5)
    ax.plot(p.x[-1],p.y[-1],'o',ms=7.8,mfc=c,mec='white',mew=1.15,zorder=7)
    a=p.psi[-1]*np.pi/180
    u=np.array([p.x[-1],p.y[-1]])
    v=u+(1.85 if wide else .61)*np.array([np.cos(a),np.sin(a)])
    ax.add_patch(FancyArrowPatch(u,v,arrowstyle='-|>',color=INK,shrinkA=2.5,shrinkB=0,
        linewidth=1.45,mutation_scale=12,zorder=6))

def route(q):
    f=plate('六周期后，A 的回环缩小，B 的轨迹随偏航弯向前方',
        '同一中线磁铁，球心 (6, 0, −60) mm，每圈 180 ms。各自以磁铁起转时的质心为原点。俯视图中 +X 向前，+Y 向左，+Z 朝向读者。',21,'MAG-018   /   H')
    stamps(f)
    ax=f.add_axes([.081,.183,.479,.553])
    ax.set(xlim=(-2.6,15.5),ylim=(-1.1,13.4),xticks=np.arange(-2,15,2),yticks=np.arange(0,13,2))
    ax.set_aspect('equal')
    draw_grid(ax)
    for j in (0,2,1):track(ax,q[j],PENS[j])
    ax.set_ylabel('ΔY   /   mm      ↑ 左移')
    ax.set_xlabel('ΔX   /   mm      → 前进')
    ax.plot(0,0,'o',ms=5.7,mfc=INK,mec='white',zorder=8)
    ax.text(0,-.67,'起点',fontsize=9,ha='center',c=INK)
    for p,c,tag,offset in zip(q,PENS,['初形','A','B'],[(-32,6),(-32,4),(-7,13)]):
        ax.annotate(tag,(p.x[-1],p.y[-1]),offset,textcoords='offset points',c=c,ha='center',
             va='center',weight='bold',size=11,path_effects=THIN,
             arrowprops=None if tag=='B' else dict(arrowstyle='-',lw=.7,color=c,shrinkB=4))
    ax.text(8.2,4.35,f'B   机头右转 {-q[2].dr[-1]:.2f}°',c=PENS[2],size=11,weight='bold',path_effects=THIN)
    ax.text(8.2,3.41,'后四步的运动方向',c=NOTE,size=10)
    b=q[2].m['score']
    ax.text(8.2,2.56,f'世界 {-b["world_angle"]:.1f}°    机体 {-b["body_angle"]:.1f}°',c=INK,size=10.5,weight='bold')
    label(f,.59,.805,'局部放大    /    A 从第二步起回退',12.4,BLUE,1)
    ax=f.add_axes([.6,.475,.352,.275])
    ax.set(xlim=(-1.97,2.22),ylim=(-.34,2.26),xticks=[-1,0,1,2],yticks=[0,1,2])
    ax.set_aspect('equal');draw_grid(ax)
    track(ax,q[1],BLUE,False)
    ax.plot(0,0,'o',ms=5.7,mfc=INK,mec='white',zorder=7)
    for j,delta in enumerate([(-7,-10),(11,-8),(11,5),(10,7),(9,7),(5,9),(-3,10)]):
        ax.annotate(str(j),(q[1].x[j*T],q[1].y[j*T]),delta,ha='center',va='center',
            textcoords='offset points',size=9,c=BLUE if j else INK,weight='bold',path_effects=THIN,zorder=8)
    ax.set_xlabel('ΔX   /   mm',fontsize=9,labelpad=1)
    ax.set_ylabel('ΔY   /   mm',fontsize=9)
    rule(f,.395,.588,.951)
    for x,name in zip([.59,.754,.85,.946],['六周期累计','ΔX  (mm)','ΔY  (mm)','偏航变化']):
        label(f,x,.355,name,10.1,NOTE,1,'left' if x<.65 else 'right')
    for j,(p,tag,c) in enumerate(zip(q,['初形  V01','A  HA','B  HB'],PENS)):
        y=.296-.068*j
        label(f,.59,y,tag,11,c,1)
        label(f,.754,y,f'{p.x[-1]:+.2f}',11,c,1,'right')
        label(f,.85,y,f'{p.y[-1]:+.2f}',11,c,1,'right')
        label(f,.946,y,f'{p.dr[-1]:+.2f}°',11,c,1,'right')
    foot(f,'圆点标记周期末的质心，深色箭头指向末帧机头。两幅俯视图各自等比例。负偏航表示向右转。','COMSOL    /    32 × 6 × 8')
    export(f,'21_zup_endpoints')

def diagnosis(q):
    f=plate('A 压低了横漂但持续回退，B 横移增强并伴随大幅右转',
        '上排将每毫秒的质心移动投影到当时的机体方向，再按周期累加。下排在固定世界坐标中检验转向和净步长。',22,'MAG-018   /   H')
    stamps(f)
    label(f,.943,.805,'驱动周期 180 ms    /    六步使用相同相位',10,NOTE,0,'right')
    title=['机体纵向净位移   /   mm','机体左移净位移   /   mm','相对起转时的偏航   /   °','地面上的每步净位移   /   mm']
    hint=['正值向前','正值向左','负值向右转','虚线为 1 mm']
    ticks=[[-.5,0,.5,1,1.5],[0,2,4,6],[0,-20,-40,-60,-80],[0,1,2,4,6,8]]
    lim=[(-.83,1.85),(-.3,7.8),(-82,5),(0,8.25)]
    for k in range(4):
        x=.081+.463*(k%2);y=.515-.356*(k//2)
        label(f,x,y+.218,title[k],12,INK,1);label(f,x+.396,y+.218,hint[k],9.6,NOTE,0,'right')
        ax=f.add_axes([x,y,.396,.18])
        ax.set(ylim=lim[k],yticks=ticks[k])
        draw_grid(ax)
        if k==2:
            ax.set(xlim=(0,6.5),xticks=range(7))
            for p,c in zip(q,PENS):
                ax.plot(np.arange(len(p.dr))/T,p.dr,c=c,lw=1.6)
                ax.plot(np.arange(7),p.dr[::T],'o',ms=4.5,c=c,mec='white',mew=.68)
                ax.text(6.07,p.dr[-1],f'{p.dr[-1]:.1f}°',size=8,c=c,va='center',weight='bold')
        else:
            ax.grid(False,axis='x');ax.set(xlim=(.45,6.57),xticks=np.arange(1,7))
            if k==3:ax.axhline(1.,lw=1,ls=(0,(4,2)),c=INK,zorder=5)
            if k==0:ax.axhline(0,lw=.8,c=NOTE)
            for j,(p,c) in enumerate(zip(q,PENS)):
                v=(p.u,p.v,None,p.length)[k]
                pos=np.arange(1,7)+.25*(j-1)
                ax.bar(pos,v,.227,color=c)
                if k!=0 or j==1:
                    ax.text(pos[-1],v[-1]+(.1 if k else -.07),f'{v[-1]:.2f}',color=c,fontsize=8,
                            ha='center',va='bottom' if k else 'top',weight='bold',path_effects=THIN,zorder=6)
        if k>=2:ax.set_xlabel('驱动周期',fontsize=10,labelpad=2)
    assert min(q[2].length)>1 and all(p.m['peak']>9 for p in q)
    foot(f,f'B 的六步均超过 1 mm，侧倾峰值 {q[2].m["roll"]:.2f}° 超过 12° 限值。三组法向反力峰值均超过 9 倍自重。','COMSOL    /    32 × 6 × 8')
    export(f,'22_zup_cycles')

if __name__=='__main__':
    q=load_high()
    stats(q)
    route(q)
    diagnosis(q)
