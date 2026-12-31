"""Z-up diagnostics for the locked 019 A experiment. No new solves."""
from evidence18 import *
from mesh18 import OFS
from matplotlib.ticker import MultipleLocator
from types import SimpleNamespace

# Right-handed passive change of coordinates. Solver XYZ -> forward, left, up.
ROT=np.array([[1,0,0],[0,0,-1],[0,1,0]])
assert np.linalg.det(ROT)==1
T=180
ROOT=OUT/'zup'
ROOT.mkdir(exist_ok=True)
CYCLE=['#456789','#2f69af','#108b92','#05816c','#cd8124','#b23757']
def audit(n):
    t=paths(n)
    spec=read(OUT/'native'/(n+'.json'))['spec']
    init=read(OUT/'native'/'C07.json')['spec']
    lock=read(OUT/'lock.json')
    assert spec['pose']==init['pose'] and spec['rig']==init['rig']==lock['rig']
    assert spec['root']==init['root']=='A'
    assert (spec['level']=='H')==(n in ('V01','HA','HB'))
    if n in ('HA','HB'):
        pair=read(OUT/'endpoints.json')[n[1]]
        assert pair['accepted'] and pair['high']==n
        parent=read(OUT/'native'/(pair['name']+'.json'))['spec']
        assert spec['hashes']==parent['hashes'] and spec['rig']==parent['rig']
    assert (spec['rig']['x'],spec['rig']['z'],spec['rig']['h'],spec['rig']['T'],spec['rig']['boot'])==(6,0,60,T,'P')
    if n=='V01':assert spec['hashes']==init['hashes']
    np.testing.assert_array_equal(t['ms'],np.arange(spec['end_ms']+1))
    t=t[2*T:]
    p=np.c_[t['X'],t['Y'],t['Z']]@ROT.T
    x,y,z=(p-[*p[0,:2],0]).T
    psi=-t['yaw']
    rad=np.deg2rad((psi[:-1]+psi[1:])/2)
    du=np.diff(t['bx']);dv=-np.diff(t['bz'])
    fx=du*np.cos(rad);sx=-dv*np.sin(rad)
    fy=du*np.sin(rad);sy=dv*np.cos(rad)
    np.testing.assert_allclose(fx+sx,np.diff(x),rtol=0,atol=1.e-8)
    np.testing.assert_allclose(fy+sy,np.diff(y),rtol=0,atol=1.e-8)
    def cycle(v):return v.reshape(-1,T).sum(1)
    dx,dy,u,v,longx,sidex,longy,sidey=map(cycle,(np.diff(x),np.diff(y),du,dv,fx,sx,fy,sy))
    summary=[]
    for j in range(len(dx)):
        lo=j*T;hi=lo+T;a=slice(lo,hi+1)
        summary.append(dict(case=n,grid=spec['level'],cycle=j+1,elapsed_ms=hi,
            cum_X_mm=x[hi],cum_Y_mm=y[hi],Z_above_floor_mm=z[hi],
            dX_mm=dx[j],dY_mm=dy[j],planar_mm=np.hypot(dx[j],dy[j]),
            forward_mm=u[j],left_mm=v[j],forward_to_X_mm=longx[j],left_to_X_mm=sidex[j],
            forward_to_Y_mm=longy[j],left_to_Y_mm=sidey[j],
            heading_deg=psi[hi],yaw_from_start_deg=psi[hi]-psi[0],cycle_yaw_deg=psi[hi]-psi[lo],
            peak_to_peak_X_mm=np.ptp(x[a]),min_X_rel_step_mm=x[a].min()-x[lo],
            min_X_phase_ms=np.argmin(x[a]),min_Z_mm=min(z[a]),max_Z_mm=max(z[a]),
            roll_span_deg=np.ptp(t['roll'][a]),max_abs_FmagY_mN=max(abs(t['FmagZ'][a]))*1000,
            contact_max_over_weight=t['N_by_W'][a].max()))
    return SimpleNamespace(n=n,t=t,x=x,y=y,z=z,psi=psi,u=u,v=v,dx=dx,dy=dy,longx=longx,sidex=sidex,
        summary=summary,world=np.degrees(np.arctan2(y[-1],x[-1])),body=np.degrees(np.arctan2(sum(v),sum(u))))

def draw_grid(ax):
    ax.set_axisbelow(True)
    ax.grid(True,color='#dee7ec',lw=.72)
    ax.tick_params(labelsize=9,pad=5)

def geometry(ax):
    pose,a=historic('A')
    j=int(np.argmin(abs(sh.Z)))
    assert abs(sh.Z[j])<1.e-9
    # True plane section, including the chord of the offset round cell.
    for p,c in zip(a,BODY):
        ax.contourf(sh.X,sh.Y+OFS[1],p[:,:,j].T,levels=[0,1.e8],colors=[c],zorder=3)
    for i,(x,y,z) in enumerate(pose['Q']):
        w,h=(2*np.sqrt(25-z*z),2.5) if not i else (18,4)
        ax.add_patch(Rectangle((x-w/2,y+OFS[1]-h/2),w,h,fc=[PUR,BLUE][i],ec='white',lw=.5,zorder=4))
    ax.set(xlim=(-24,106),ylim=(-90,27),xticks=[-20,0,20,40,60,80,100],yticks=[-80,-60,-40,-20,0,20])
    ax.set_aspect('equal')
    draw_grid(ax)
    ax.axhline(0,color=INK,lw=1.4)
    ax.plot([6,6],[-60,20],ls=':',lw=1,color=NOTE)
    ax.add_patch(plt.Circle((6,-60),25,fc='#d9eeeb',ec=TEAL,lw=1.6,zorder=4))
    ax.plot(6,-60,'o',color=TEAL,ms=4,zorder=7)
    ax.annotate('',(6,-41),(6,-60),arrowprops=dict(arrowstyle='-|>',lw=2,color=TEAL,mutation_scale=15),zorder=6)
    a=np.linspace(np.pi/2,.09,40)
    ax.plot(6+15*np.cos(a),-60+15*np.sin(a),color=TEAL,lw=1.4,zorder=7)
    ax.annotate('',(21,-61),(20.6,-56),arrowprops=dict(arrowstyle='-|>',lw=1.3,color=TEAL,mutation_scale=10),zorder=7)
    ax.text(6,-73,'Ø 50 mm',ha='center',c=TEAL,size=10,weight='bold',zorder=7)
    ax.annotate('',(37,0),(37,-60),arrowprops=dict(arrowstyle='<->',lw=1,color=NOTE))
    ax.plot([31,40],[-60,-60],color=NOTE,lw=.8)
    ax.text(37,-30,'60 mm',ha='center',va='center',rotation=90,c=NOTE,size=10,
        bbox=dict(fc='white',ec='none',pad=2))
    ax.text(78,-7,'地面  Z = 0',ha='center',size=10,c=NOTE)
    ax.text(50,-28,'球心固定于中线',weight='bold',size=11,c=TEAL)
    ax.text(50,-38,'(6, 0, −60) mm',size=11,c=TEAL)
    ax.text(50,-57,'磁矩在 XZ 平面旋转',size=10.5,c=INK)
    ax.text(50,-67,'+Z → +X → −Z → −X',size=10,c=NOTE)
    ax.text(50,-77,'每圈 180 ms',size=10,c=NOTE)
    ax.set_xlabel('世界 X  /  mm     → 前进',fontsize=10)
    ax.set_ylabel('世界 Z  /  mm     ↑ 高度',fontsize=10)

def branches(q):
    a,b=q[1:]
    f=plate('同一中线磁场下，两个分支如何移动','右手坐标系     +X 为初始前进方向，+Y 指向机器人初始左侧，+Z 竖直向上。两支只更新外壳和磁芯形态。',18,'MAG-018   /   L')
    label(f,.045,.805,'侧视   XZ     |     机器人与球形磁铁的实际位置',13,INK,1)
    label(f,.045,.754,'预加载前的中线截面，横纵等比例。球心位于质心后方。',10,NOTE)
    geometry(f.add_axes([.088,.198,.388,.526]))
    label(f,.535,.805,'俯视   XY     |     两周期质心轨迹',13,INK,1)
    label(f,.535,.754,'各自以起转时为原点，空心点为第一步末，实心点为第二步末。',10,NOTE)
    ax=f.add_axes([.573,.367,.373,.353])
    colors=[NOTE,BLUE,TEAL]
    xhi=max(2.06,max(max(p.x) for p in q)+.08)
    yhi=max(.84,max(max(p.y) for p in q)+.13)
    ax.set(xlim=(-.28,xhi),ylim=(-.24,yhi))
    ax.set_aspect('equal')
    ax.xaxis.set_major_locator(MultipleLocator(.5))
    ax.yaxis.set_major_locator(MultipleLocator(.2))
    draw_grid(ax)
    for p,c in zip(q,colors):
        ax.plot(p.x,p.y,color=c,lw=1.4,alpha=.67)
        ax.plot(p.x[T],p.y[T],'o',ms=6,mec=c,mew=1.2,mfc='white',zorder=5)
        ax.plot(p.x[-1],p.y[-1],'o',ms=8,mew=1.2,mec='white',mfc=c,zorder=6)
    for p,c,tag,(h,v) in zip(q,colors,['初形','A','B'],[(-9,14),(18,-18),(-15,2)]):
        ax.annotate(tag,(p.x[-1],p.y[-1]),(h,v),textcoords='offset points',color=c,weight='bold',
            va='center',ha='center',bbox=dict(fc='white',ec='none',pad=.7),zorder=8)
    ax.plot(0,0,'o',color=INK,ms=5)
    ax.text(-.195,0,'起点',ha='center',va='center',c=INK,fontsize=9)
    ax.set_xlabel('ΔX  /  mm     → 前进',fontsize=10)
    ax.set_ylabel('ΔY  /  mm     ↑ 左移',fontsize=10)
    label(f,.534,.288,'两周期合计   /   世界坐标',10,NOTE,1)
    for j,(p,c,tag) in enumerate(zip(q,colors,['初形','A','B'])):
        h=.246-.048*j
        label(f,.534,h,f'{tag}   {p.n}',10.2,c,1)
        label(f,.65,h,f'ΔX  {p.x[-1]:+.3f} mm',10.2,c)
        label(f,.764,h,f'ΔY  {p.y[-1]:+.3f} mm',10.2,c)
        label(f,.952,h,f'{p.world:+.1f}°',10.2,c,1,'right')
    label(f,.952,.288,'净位移方向',10,NOTE,1,'right')
    foot(f,'两支均由 3163_019_A 出发。粗网格短程只能比较早期响应，不能确认持续横行。角度相对 +X，朝 +Y 为正。','COMSOL    /    16 × 6 × 5')
    export(f,'18_zup_branches')

def turn(p):
    f=plate('回环为什么越画越大？','共同初形 V01，原网格六周期。左图只看水平面，右图将真实高度、偏航和前向位移分开。计时从球磁铁开始旋转算起。',19,'MAG-018   /   H')
    label(f,.048,.807,'俯视   XY     |     质心向左偏，机头向右转',13,INK,1)
    label(f,.048,.763,'线条为逐毫秒轨迹，数字为周期末，深色箭头为机头朝向。',10,NOTE)
    ax=f.add_axes([.079,.188,.382,.541])
    ax.set(xlim=(-2.35,7.3),ylim=(-.72,9.95),xticks=np.arange(-2,8,2),yticks=np.arange(0,11,2))
    ax.set_aspect('equal')
    draw_grid(ax)
    ax.set_xlabel('ΔX  /  mm     → 前进')
    ax.set_ylabel('ΔY  /  mm     ↑ 左移')
    for j,c in enumerate(CYCLE):
        a=slice(j*T,(j+1)*T+1)
        ax.plot(p.x[a],p.y[a],color=c,lw=1.9)
    for j,(h,v) in enumerate([(-10,-9),(9,-8),(5,10),(-5,10),(-7,10),(-8,10),(-6,10)]):
        x,y,psi=p.x[j*T],p.y[j*T],np.deg2rad(p.psi[j*T])
        c=([INK]+CYCLE)[j]
        ax.plot(x,y,'o',mfc=c,ms=6,mec='white',mew=.8,zorder=7)
        if j>=1:
            ax.annotate('',(x+.98*np.cos(psi),y+.98*np.sin(psi)),(x,y),
                arrowprops=dict(arrowstyle='-|>',lw=1.3,color=INK,mutation_scale=11,shrinkA=0,shrinkB=0),zorder=6)
        ax.annotate(f'{j}',(x,y),(h,v),textcoords='offset points',c=c,size=10,weight='bold',ha='center',va='center',zorder=9,
            bbox=dict(fc='white',ec='none',pad=.45,alpha=.86))
    ax.text(3.46,4.68,'第 6 步',weight='bold',size=11,c=CYCLE[-1])
    ax.text(3.46,3.93,f'先回撤 {abs(p.summary[-1]["min_X_rel_step_mm"]):.2f} mm',size=10,c=INK)
    ax.text(3.46,3.22,f'最终 ΔX  {p.dx[-1]:+.2f} mm',size=10,c=INK)
    ax.text(3.46,2.51,f'最终 ΔY  {p.dy[-1]:+.2f} mm',size=10,c=INK)
    def strip(y,vals,c,limits,ticks):
        ax=f.add_axes([.56,y,.386,.107])
        ax.set(xlim=(0,6),ylim=limits,xticks=range(7),yticks=ticks)
        draw_grid(ax)
        ax.plot(np.arange(len(vals))/T,vals,lw=1.65,c=c)
        ax.plot(np.arange(7),vals[::T],'o',ms=4,c=c,clip_on=False)
    label(f,.52,.807,'质心高度   Z    /    mm',12,INK,1)
    label(f,.947,.807,f'距地 {p.z.min():.2f} 至 {p.z.max():.2f} mm',10,BLUE,1,'right')
    strip(.666,p.z,BLUE,(6.5,10.1),[7,8,9,10])
    label(f,.52,.592,'相对起转时的偏航   /   °',12,INK,1)
    label(f,.947,.592,f'累计向右转 {p.psi[0]-p.psi[-1]:.1f}°',10,TEAL,1,'right')
    strip(.457,p.psi-p.psi[0],TEAL,(-50,4),[0,-20,-40])
    label(f,.52,.383,'每步的世界 ΔX 来自哪里？   /   mm',12,INK,1)
    label(f,.52,.341,'机体前后移投影',10,BLUE,1)
    label(f,.665,.341,'机体横移投影',10,CYCLE[-1],1)
    label(f,.946,.341,f'第 6 步横移占 {p.sidex[-1]/p.dx[-1]:.1%}',10,CYCLE[-1],1,'right')
    ax=f.add_axes([.56,.167,.386,.15])
    a=np.arange(1,7)
    ax.bar(a-.171,p.longx,width=.335,color=BLUE)
    ax.bar(a+.171,p.sidex,width=.335,color=CYCLE[-1])
    ax.set(xlim=(.52,6.61),ylim=(-.95,4.33),xticks=a,yticks=[-1,0,1,2,3,4])
    ax.axhline(0,c=NOTE,lw=.75)
    draw_grid(ax);ax.grid(False,axis='x')
    for j in (0,3,4,5):
        for arr,sgn,c in [(p.longx,-1,BLUE),(p.sidex,1,CYCLE[-1])]:
            if abs(arr[j])>.25:
                v=arr[j]
                ax.text(j+1+.176*sgn,v+.08*np.sign(v),f'{v:.2f}',c=c,ha='center',va='bottom' if v>=0 else 'top',size=8)
    ax.set_xlabel('驱动周期    /    每周期 180 ms',fontsize=10)
    foot(f,'两项投影由每毫秒的机体位移和 PCB 朝向计算。V01 接触峰值达到 12.93 倍自重，超过 9 倍筛选线，仅作诊断。','COMSOL    /    32 × 6 × 8')
    export(f,'19_zup_turn')

def phase(p):
    f=plate('同一磁场相位下，回撤和横移怎样放大','共同初形 V01。按磁铁的旋转相位对齐各步，位移与偏航从每一步的起点重新计量。阴影为后半周期。',20,'MAG-018   /   H')
    for j in range(6):
        label(f,.117+.145*j,.801,f'第 {j+1} 步',11,CYCLE[j],1,'center')
    names=['世界 ΔX   /   mm','世界 ΔY   /   mm','步内偏航变化   /   °','横向磁力   /   mN']
    caption=['正值向前','正值向左','负值向右转','正值指向左侧']
    series=[p.x,p.y,p.psi,-p.t['FmagZ']*1000]
    limits=[(-3.3,4.9),(-3,4),(-26,8),(-40,40)]
    ms=np.arange(T+1)
    cols=[]
    for j in range(6):
        for dt in range(0,181,45):
            k=j*T+dt
            cols.append(dict(cycle=j+1,phase_ms=dt,moment=['+Z','+X','-Z','-X','+Z'][dt//45],
                rel_X_mm=p.x[k]-p.x[j*T],rel_Y_mm=p.y[k]-p.y[j*T],height_mm=p.z[k],
                relative_yaw_deg=p.psi[k]-p.psi[j*T],FmagY_mN=series[-1][k],N_over_W=p.t['N_by_W'][k]))
    savecsv(ROOT/'quarters.csv',cols)
    for k,v in enumerate(series):
        x=.084+.46*(k%2);y=.486-.336*(k//2)
        label(f,x,y+.242,names[k],12,INK,1)
        label(f,x+.393,y+.242,caption[k],10,NOTE,0,'right')
        ax=f.add_axes([x,y,.393,.207])
        ax.axvspan(90,180,color='#edf5f5',zorder=-2)
        ax.set(xlim=(0,180),ylim=limits[k],xticks=[0,45,90,135,180])
        draw_grid(ax);ax.axhline(0,color=NOTE,lw=.8,zorder=1)
        for j,c in enumerate(CYCLE):
            d=v[j*T:(j+1)*T+1]-(v[j*T] if k!=3 else 0)
            ax.plot(ms,d,c=c,lw=1.5 if j!=5 else 2)
            if j==5:
                ax.plot(ms[::45],d[::45],'o',c=c,ms=4,clip_on=False)
        if k>=2:ax.set_xlabel('步内时间  /  ms',fontsize=10,labelpad=3)
    foot(f,'第 6 步前半程向右移 2.34 mm，后半程向左移 5.71 mm。横向磁力交替变号，不能由峰值单独推断净位移。','COMSOL    /    32 × 6 × 8')
    export(f,'20_zup_phase')

def main():
    end=read(OUT/'endpoints.json')
    names=['C07',end['A']['name'],end['B']['name'],'V01']
    assert names==['C07','A01d','B03','V01']
    q=list(map(audit,names))
    savecsv(ROOT/'cycles.csv',[r for p in q for r in p.summary])
    branches(q[:3]);turn(q[-1]);phase(q[-1])
    for p in q:
        print(p.n,'world (mm)',p.x[-1],p.y[-1],'world / body (deg)',p.world,p.body)
    print('Maximum error (mm)',max(abs(r['dX_mm']-r['forward_to_X_mm']-r['left_to_X_mm']) for p in q for r in p.summary))
if __name__=='__main__':main()
