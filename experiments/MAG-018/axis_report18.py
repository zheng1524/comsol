"""Display measured centerline results and separate tuning from validation."""
from axis_eval18 import *
from evidence18 import (cached,plate,label,foot,export,TEAL,INK,BLUE,NOTE,RED,GRID,Rectangle,Line2D,decorate,paths)
from base18 import historic,sh
from pathlib import Path
from matplotlib.patches import Circle

def placement_figure(data):
    stem='14_centerline'
    names=[n for n in sorted(data) if tag(n) and data[n]['solved']]
    if not names:return []
    current=read(TRACK)['current'] if TRACK.is_file() else {}
    chosen=current.get('center')
    saved=cached(stem,[sha(Path(__file__)),sha(BASE/'axis_eval18.py'),chosen]+[sha(OUT/'metrics'/(n+'.json')) for n in names])
    if saved:
        f=plate('磁铁保持在机身中线，前后位置如何改变步长','019 A    /    球心横向偏置为零    /    周期 180 ms    /    两个完整驱动周期，包含起步',14,'COMSOL   /   L')
        label(f,.059,.793,'球心相对初始构型的位置',14,INK,1)
        label(f,.540,.793,'沿机身纵轴的净位移',14,INK,1)
        ax=f.add_axes([.073,.272,.414,.463])
        ax.set_aspect('equal',adjustable='box')
        pose,a=historic('A')
        j=np.argmin(abs(sh.Z))
        for z,col in zip(a,['#bdd4dd',TEAL,'#e5973c']):
            ax.contourf(sh.X,sh.Y+1.2,z[:,:,j].T,levels=[0,1e8],colors=[col])
        for k,(x,y,z) in enumerate(pose['Q']):
            w,h=(18,4) if k else (2*np.sqrt(25-z*z),2.5)
            ax.add_patch(Rectangle((x-w/2,y+1.2-h/2),w,h,fc=['#9166ab','#28558f'][k]))
        ax.axhline(0,c=NOTE,lw=1)
        ax.axvline(68.0593,c=NOTE,lw=.8,ls=(0,(3,3)))
        ax.annotate('前进',xy=(135,10),xytext=(106,10),va='center',fontsize=9.3,color=INK,
                    arrowprops={'arrowstyle':'->','color':INK})
        ax.set_xlim(-14,150);ax.set_ylim(-103,25)
        ax.set_xlabel('球心 X    /    mm',labelpad=7);ax.set_ylabel('相对地面高度 Y    /    mm')
        ax.set_xticks([0,40,80,120]);ax.set_yticks([-100,-75,-50,-25,0,20])
        def hue(r):
            if not r['physical']:return RED
            if r['positive'] and r['aligned']:return TEAL
            if r['consistent_x'] and not r['positive']:return BLUE
            return NOTE
        selected=[chosen] if chosen else ['C01','C02']
        for n in names:
            v=data[n];x=v['x'];y=-v['h'];color=hue(v)
            if n in selected:
                ax.add_patch(Circle((x,y),25,ec=color,fc='none',lw=1.2,ls=(0,(4,2))))
                ax.annotate(n,(x,y),xytext=(0,-16),textcoords='offset points',ha='center',color=color,weight='bold',fontsize=9.6,
                    bbox={'fc':'white','ec':'none','alpha':.90,'pad':1.1})
            ax.scatter(x,y,s=42,fc=color,ec='white',lw=.75,zorder=5)
        label(f,.069,.187,'竖虚线为初始质心。虚线圆按球磁体实径 50 mm 绘制。',9.6,NOTE)
        label(f,.069,.137,'绿色为小角度前进，蓝色为后退，红色为物理筛选未过，灰色为其余。',9.35,NOTE)
        # Each solved point has two data marks. Rank in the same way at all stages.
        order=sorted(names,key=lambda n:data[n]['bx'],reverse=True)
        bx=f.add_axes([.582,.225,.353,.504])
        bx.axvline(0,color=INK,lw=.9);bx.grid(axis='x',lw=.55,c=GRID)
        for i,n in enumerate(order):
            v=data[n];col=hue(v)
            d=np.asarray(v['cycles'])[:,2]
            shift=.09 if len(order)>8 else .14
            bx.plot(d,[i-shift,i+shift],color=col,lw=1.25,zorder=2)
            for j,x in enumerate(d):
                y=i+(2*j-1)*shift
                bx.scatter([x],[y],s=34 if len(order)<14 else 22,fc=col if j else 'white',ec=col,lw=1.3,zorder=3)
                if len(order)<=6:
                    right=x>0
                    bx.annotate(f'{x:+.3f}',(x,y),xytext=(-6 if right else 6,9 if j==0 else -9),textcoords='offset points',
                         ha='right' if right else 'left',va='center',color=col,fontsize=9.3,
                         bbox={'fc':'white','ec':'none','alpha':.83,'pad':.35})
        bx.set_ylim(len(order)-.4,-.6);bx.set_yticks(range(len(order)),order,fontsize=9 if len(order)<14 else 8)
        bx.set_xlabel('机体 X    /    mm 每周期',labelpad=6)
        bx.margins(x=.12)
        if chosen and chosen in order:bx.get_yticklabels()[order.index(chosen)].set_weight('bold')
        label(f,.933,.789,'○  周期 1       ●  周期 2',9.6,NOTE,0,'right')
        label(f,.564,.121,'负值表示后退。毫米级判据另按平面净位移逐周期计算。',9.5,NOTE)
        foot(f,'左图为中线纵剖面，球心仅沿 X 和高度移动。右图比较两次同相位的步长，未使用峰峰值。','MAG-018   ·   16 × 6 × 5')
        export(f,stem);saved()
    return ['','![中线球心位置和两步位移](figures/14_centerline.png)']

def first_pair(metrics):
    from bend18 import record
    ns=['C01','C02']
    if not all(n in metrics and metrics[n]['solved'] for n in ns):return []
    out=[];waves=[];T=180
    for n in ns:
        m=metrics[n]
        assert m['rig']['h']==65 and m['rig']['T']==T and m['rig']['z']==0
        track=paths(n)
        stats=record(n,m)
        traj=OUT/'deformation'/(n+'.csv')
        if not stats or not traj.is_file():return []
        bend=np.genfromtxt(traj,delimiter=',',names=True)
        for j,d in enumerate(stats):
            t=(2+j)*T;v=track[t:t+T+1]
            x=v['bx']-v['bx'][0];load=v['N_by_W']
            # The next cycle resets the reference. Use this cycle's true end.
            a=np.r_[bend['from_cycle_mm'][t:t+T],d['bend_end']]
            np.testing.assert_allclose([x[-1],a.max(),load.max()],[d['body_X'],d['bend_peak'],d['load_peak']],atol=1.e-8,rtol=0)
            waves.append((x,a,load))
            out.append(dict(case=n,cycle=j+1,preload_X=m['preload'][0],x_min=x.min(),t_min=int(x.argmin()),
                x_max=x.max(),t_max=int(x.argmax()),x_end=x[-1],z_end=d['body_Z'],return_from_max=x.max()-x[-1],
                bend_peak=a.max(),bend_ms=int(a.argmax()),contact_peak=load.max(),contact_ms=int(load.argmax())))
    savecsv(OUT/'axis_first_pair.csv',out)
    stem='15_cycle_detail'
    save=cached(stem,[sha(Path(__file__)),sha(OUT/'axis_first_pair.csv')]+[metrics[n]['trace_sha'] for n in ns])
    u,v,w,q=out
    if save:
        f=plate(f"后置磁铁首步一度前进 {u['x_max']:.2f} mm，周期末剩 {u['x_end']:.2f} mm",
                "每周期起点归零，两步按驱动相位对齐。圆点为周期末净位移，三角形标出峰值载荷。左右两列使用相同纵轴。",15,'COMSOL   /   L')
        limits=[(-1.55,1.67),(-.03,.92),(-.35,10.7)]
        for k,left in enumerate([.093,.561]):
            n=ns[k];m=metrics[n]
            label(f,left,.802,f"{n}     "+['磁铁在后','磁铁在前'][k]+f"    X = {m['rig']['x']} mm",13,INK,1)
            label(f,left,.755,f"预加载 ΔX {m['preload'][0]:+.3f} mm    ·    不计入步长",9.8,NOTE)
            for rowid,(bottom,high) in enumerate([(.514,.205),(.336,.137),(.159,.137)]):
                ax=f.add_axes([left,bottom,.373,high]);decorate(ax)
                ax.set_xlim(0,T);ax.set_ylim(*limits[rowid])
                ax.set_xticks([0,45,90,135,180]);ax.tick_params(labelsize=8.7)
                if rowid<2:ax.tick_params(labelbottom=False)
                else:ax.set_xlabel('周期内时间    /    ms',labelpad=5,fontsize=9.5)
                ax.set_ylabel(['机体 X    /    mm','动态形变    /    mm','载荷    /    自重'][rowid],fontsize=9.6)
                ax.set_yticks([[-1,0,1],[0,.4,.8],[0,3,6,9]][rowid])
                if rowid==0:
                    ax.axhline(0,c=NOTE,lw=.7)
                    ax.axhline(1,c=TEAL,lw=.8,ls=(0,(3,3)))
                if rowid==2:ax.axhline(9,c=RED,lw=.8,ls=(0,(3,3)))
                for j,color in enumerate([BLUE,RED]):
                    y=waves[2*k+j][rowid]
                    ax.plot(np.arange(T+1),y,c=color,lw=1.9,ls=(0,(4,2)) if j else '-',label=f"第 {j+1} 周期")
                    if rowid==0:
                        ax.scatter(T,y[-1],s=32,color=color,ec='white',lw=.6,clip_on=False,zorder=4)
                        ax.annotate(f'{y[-1]:+.3f}',(T,y[-1]),xytext=(5,7 if j==0 else -7),
                           textcoords='offset points',ha='left',va='center',color=color,fontsize=9.4,weight='bold',
                           bbox={'fc':'white','ec':'none','alpha':.85,'pad':.4})
                    if rowid==2:
                        ax.scatter(y.argmax(),y.max(),marker='^',s=36,ec='white',lw=.6,c=color,zorder=4)
                if rowid==0 and k==1:ax.legend(ncol=2,loc='upper center',frameon=False,fontsize=9.5)
                if rowid==2 and k==0:
                    ax.annotate(f"{v['contact_peak']:.2f} 倍   /   {v['contact_ms']} ms",(v['contact_ms'],v['contact_peak']),
                        xytext=(10,-12),textcoords='offset points',color=RED,fontsize=9,weight='bold')
        foot(f,'动态形变为扣除整体平移与转动后的质量加权 RMS。虚线标出前进 1 mm 和载荷 9 倍自重。','MAG-018   ·   019 A')
        export(f,stem);save()
    return ['','### 同一高度下的周期内变化','','![周期内净位移、动态形变与法向载荷](figures/15_cycle_detail.png)','',
        f"C01 第一步在 {u['t_max']} ms 到达最远点，随后回缩 {u['return_from_max']:.3f} mm。第二步第 {v['contact_ms']} ms 出现 {v['contact_peak']:.2f} 倍自重的载荷，至第 {v['t_min']} ms 已相对本步起点后退 {abs(v['x_min']):.3f} mm。时序相关不能证明载荷峰值导致后退。",'',
        f"C02 两步动态形变峰值为 {w['bend_peak']:.3f} 和 {q['bend_peak']:.3f} mm，均高于 C01 的 {u['bend_peak']:.3f} 和 {v['bend_peak']:.3f} mm，结果却是持续后退。仅凭动态形变幅度不能判断前进方向，也不能在改形前推断信赖域是否太小。[首批周期数据](results/axis_first_pair.csv)"]

def report(metrics,stage):
    data=load_axis(metrics,verify=True)
    ranked=audit_table(data)
    current=read(TRACK)['current'] if TRACK.is_file() else dict(level='L',batch=A['initial'])
    pool=by_place(data)
    low=[v for n,v in data.items() if tag(n)]
    full=[g for g in windows(pool) if g['complete']]
    met=[g['center'] for g in full if g['targets']]
    plus=[g['center'] for g in full if g['qualified'] and g['positive']]
    doc=['','## 中线工作区与双分支试验','',
         '球心坐标为 (X, −h, 0) mm。X 指向机身前方，h 为球心到地面的垂直距离，左右偏置 Z 固定为零。019 A 初始质心 X 约 68.06 mm。首批 C01 与 C02 固定 h = 65 mm、周期 180 ms，球心 X 分别为 16 与 120 mm。两者与初始质心的前后间距都约 52 mm。','',
         f"中线新增 {sum(r['solved'] for r in low)} 次完整短程，{len(low)-sum(r['solved'] for r in low)} 次没有完整输出。已测齐 {len(full)} 组五点邻域。符合小横漂、姿态、步长和空间差异要求的中心为 "+('、'.join(met) or '暂无')+'。其中正向且各点通过时间重复性检查的中心为 '+('、'.join(plus) or '暂无')+'。']
    if current['level']=='L':
        doc+=['','当前批次为 '+ '、'.join(x[0] for x in current['batch'])+'。尚未冻结双分支起点。']
    if current['level']=='end':
        doc+=['','本次筛选没有得到具备完整邻域测量的可用中心，未作方向选择结论。']
    if current.get('center'):
        c=data[current['center']];g=cross(pool,(c['x'],c['h']))
        doc+=['',f"入选复核的中心为 **{c['name']}**，X = {c['x']} mm，h = {c['h']} mm，球面到地面的最近距离为 {c['h']-25} mm。"]
        if not g['qualified'] or not g['positive']:
            doc+=['','**该中心只用于探索性改形。** 尚未得到稳定、逐周期毫米级的前进区域。达到毫米级的后退不计作前进。']
        if current['level']=='H':doc+=['','V01 为六周期独立对照。复核后再冻结共同起点。']
    doc+=['','[本次调度记录](results/axis_plan.json) · [逐步位移](results/axis_cycles.csv) · [全部中线结果](results/axis_cases.csv) · [邻点差异](results/axis_neighbors.json) · [运行与恢复](RUN.md)']
    doc+=placement_figure(data)
    doc+=['','### 位置与实际响应','',
      '两级都列出全部驱动周期。最大横漂角取每步运动与纵轴直线的锐角，在机体和世界坐标系中取较大值。纵向正负另列。偏航变化为 PCB 姿态在驱动期内的变化。L11 和 L16 为同周期旧数据。','',
      '| 编号 | X / h mm | 各周期平面净步长 mm | 机体 X / Z mm 每周期 | 最大横漂角 | 偏航变化 | 峰值 / 自重 | 筛选 |',
      '|---|---:|---|---:|---:|---:|---:|---|']
    for v in sorted(data.values(),key=lambda v:('LCV'.index(v['name'][0]),v['name'])):
        n=v['name'];base=f"| [{n}](results/metrics/{n}.json) | {v['x']} / {v['h']} |"
        if not v['solved']:
            doc+=[base+' — | — | — | — | — | 输出未通过 |'];continue
        note=('前进' if v['positive'] else '后退' if v['consistent_x'] else '纵向反号')
        note+='，'+('物理未过' if not v['physical'] else '姿态未过' if not v['usable'] else '横漂较大' if not v['aligned']
                    else '最短步不足' if not v['millimeter'] else '重复性未过' if not v['repeatable'] else '单点通过')
        ds=' / '.join(f'{x:.3f}' for x in v['world'])
        doc.append(base+f" {ds} | {v['bx']:+.4f} / {v['bz']:+.4f} | {v['drift']:.2f}° | {v['yaw_change']:+.2f}° | {v['peak']:.2f} | {note} |")
    doc+=first_pair(metrics)
    if full:
        doc+=['','### 中心与前后、上下各 1 mm','',
             '所有邻点都与中心的同序号周期比较，各项取最大差。完整五点均做物理筛选。空间平稳要求净步长相对差 ≤20%，两个坐标系方向差 ≤15°。','',
             '| 中心 | h−、h+、X−、X+ | 最短步 mm | 步长差 | 方向差 | 最大横漂角 | 全部小角度且同向 | 空间平稳 | 每步 ≥1 mm |',
             '|---|---|---:|---:|---:|---:|---|---|---|']
        for g in full:
            names=' / '.join(v['case'] for v in g['neighbors'])
            if 'minimum' not in g:
                doc+=[f"| {g['center']} | {names} | — | — | — | — | 输出缺失 | — | — |"];continue
            flags=' | '.join('是' if g[k] else '否' for k in ['aligned','spatial','mm'])
            doc+=[f"| {g['center']} | {names} | {g['minimum']:.4f} | {g['max_fraction']:.1%} | {g['max_angle']:.2f}° | {g['drift']:.2f}° | {flags} |"]
    if 'V01' in data:
        v=data['V01']
        if v['solved']:
            g=read(OUT/'axis_transfer.json')
            doc+=['','### 共同初形原网格复核','',
                 f"V01 六步中的最短步为 {v['min_world']:.4f} mm，最大偏航 {v['max_heading']:.2f}°，最大侧倾 {v['roll']:.2f}°。"
                 +('两级满足本轮前进工况筛选。' if g['both'] else '未同时满足本轮的全部前进筛选条件。')
                 +'仅复核中心，未做原网格邻点验证。[独立验证记录](results/axis_transfer.json)']
            from fine_trace18 import reference
            doc+=reference(metrics)
        else:doc+=['','V01 没有完整可信轨迹。原网格不能用于确认该工况。']
    if all(n in data and data[n]['solved'] for n in ('C01','C02')):
        from film18 import animate
        try:
            animate(['C01','C02'],'fore_aft','中线球磁体前后对照    /    019 A 同形、同高、同周期','axis')
            doc+=['','[前后位置的真实节点同步俯视动画](animation/fore_aft.mp4) · [帧与坐标校验](animation/fore_aft.json)']
        except Exception:
            import traceback
            traceback.print_exc()
            doc+=['','前后位置动画暂未生成，原始轨迹可在逐时刻数据中核对。']
    doc+=['','毫米级判据对每个驱动周期分别检查，含第一周期。允许初始横向信号很小。双分支更新时磁铁位置、周期、充磁角和刚件保持不变。B 的横向净位移是优化目标，初形的横漂角限制不用于否决 B 的真实横行。机械臂的实际可达性仍需硬件核对。']
    return doc
