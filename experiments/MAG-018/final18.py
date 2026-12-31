"""Post-processing for frozen paired branches. Never runs a simulation."""
from evidence18 import *
from workflow18 import solution,measure,healthy
from film18 import animate,VID
from collections import Counter
def audit_files(tag,names):
    return [sha(Path(__file__))]+[sha(OUT/'metrics'/(n+'.json')) for n in names]
def sizes(lock,log):
    groups=[]
    for k in 'AB':
        group=[v for v in log if v['branch']==k and v['parent']==lock['base'] and v['name'][1:3]=='01'
               and v['role']=='joint' and v['delta_x']!='']
        groups.append(group)
    if not all(groups):return []
    key0='06_radii'
    save=cached(key0,[sha(Path(__file__)),sha(OUT/'updates.csv')])
    if save:
        f=plate('仅改变形态，步幅增量随改形尺度如何变化','同一方向的三个试探长度分别验证。横轴为几何约束应用后的实测位移。填充点为接受步，空心点为其余试算。',6,'COMSOL   /   L')
        par=read(OUT/'metrics'/(lock['base']+'.json'))['score']
        for k,group in enumerate(groups):
            left=.088+.472*k
            label(f,left,.788,['A   增强 X，压低横移','B   增强指定横移，压低 X'][k],13.8,[BLUE,TEAL][k],1)
            ax=f.add_axes([left,.235,.366,.484]);decorate(ax)
            x=[0.]+[float(v['local_um']) for v in group]
            baseline=par['bx' if k else 'bz']
            change=[v['delta_x' if k else 'delta_z'] for v in group]
            y=[0.]+[(v['delta_z']*lock['sign'] if k else v['delta_x'])*1000 for v in group]
            z=[0.]+[(abs(baseline)-abs(baseline+ev))*1000 for ev in change]
            seq=np.argsort(x)
            ax.axhline(0,c=NOTE,lw=.7)
            for j,(vals,c,t) in enumerate([(y,BLUE,'目标步长增量'),(z,TEAL,'非目标幅值减小量')]):
                ax.plot(np.array(x)[seq],np.array(vals)[seq],color=c,lw=1.6,label=t,ls='-' if not j else (0,(4,2)))
                for i,v in enumerate(group,1):
                    ax.scatter(x[i],vals[i],marker='os'[j],s=50,ec=c,fc=c if v['accepted'] else 'white',lw=1.6,zorder=4)
            ax.margins(.09,.26)
            ax.set_ylabel('机体净步长变化   /   μm 每周期')
            ax.set_xlabel('三表面 RMS 位移   /   μm',labelpad=8)
            ax.legend(loc='best',fontsize=8.3,frameon=False)
            label(f,left,.130,'试探  '+ '     '.join([f"{v['factor']:g}×  {v['local_um']:.2f} μm" for v in group]),10.1,NOTE)
        foot(f,'两条曲线都高于零表示主目标与抑制项一起改善。是否接受还要检查接触、转向与预测偏差。','MAG-018    ·    角度冻结')
        export(f,key0);save()
    out=['','![改形和净步长](figures/06_radii.png)']
    for k,group in zip('AB',groups):
        control=next((v for v in log if v['name']==k+'00c' and v['delta_x']!=''),None)
        joint=next((v for v in group if v['factor']==1),None)
        if control and joint:
            out+=['',k+' 分支首轮单梯度与修正方向在相同名义半径下的结果如下。','',
                  '| 方向 | 实际 RMS μm | 机体 X 增量 mm/周期 | 机体 Z 增量 mm/周期 | 状态 |','|---|---:|---:|---:|---|']
            for lab,v in zip(['单梯度','修正梯度'],[control,joint]):
                out.append(f"| {lab} | {v['local_um']:.3f} | {v['delta_x']:+.6f} | {v['delta_z']:+.6f} | {v['status']} |")
    return out
def bodyplate(lock,ms,names,ep):
    name='07_geometry'
    saved=cached(name,audit_files(name,names))
    if saved:
        data=[solution(n) for n in names]
        poses,fields=zip(*data)
        assert poses[0]==poses[1]==poses[2]
        summaries=[]
        for i,j in [(0,1),(0,2),(1,2)]:
            a=measure(fields[i],fields[j])
            summaries.append(dict(source=names[i],destination=names[j],**a))
        put(OUT/'geometry.json',summaries)
        f=plate('共同初形与两条路线的实尺度对照','上排以同一视角显示外壳、磁芯、电池与 PCB。下两排从下方观察，颜色表示相对共同初形的表面法向位移。',7,'019    /    形态')
        cols=[.10,.397,.694]
        for j,(n,lab,c) in enumerate(zip(names,['共同初形','A 纵向目标','B 横向目标'],[INK,BLUE,TEAL])):
            x=cols[j]
            s=ms[n]['score']
            state='' if j==0 or ep['AB'[j-1]]['accepted'] else '  ·  未接受'
            label(f,x+.123,.799,f'{lab}   {n}'+state,12.5,c,1,'center')
            label(f,x+.123,.751,f"机体 X {s['bx']:+.4f}    Z {s['bz']:+.4f} mm/周期",9.4,NOTE,0,'center')
            ax=f.add_axes([x,.567,.251,.172]);robot(ax,fields[j],poses[j])
            for i,(parts,y) in enumerate([((0,),.356),((1,2),.167)]):
                ax=f.add_axes([x,y,.251,.172])
                robot(ax,fields[0],None,parts=parts,bot=True,change=fields[j] if j else None,limit=100)
            if j:label(f,x+.122,.125,f"RMS   {summaries[j-1]['rms_um']:.2f} μm    /    峰值   {summaries[j-1]['peak_um']:.1f} μm",9.6,c,1,'center')
        for y,t in [(.648,'构型'),(.44,'外壳'),(.246,'磁芯')]:label(f,.042,y,t,11,NOTE,1)
        key(f,.117,.134,.181,100)
        foot(f,'色标单位 μm，负值向内、正值向外，超出 ±100 μm 截断。左列下方显示参考面。几何无放大。','MAG-018    ·    COMSOL 短程')
        export(f,name);saved()
    return read(OUT/'geometry.json')
def angle_gap(x,y):return abs((x-y+180.)%360.-180.)
def assessment(ms,names,sign,accepted):
    if not all(n in ms and ms[n].get('solved') for n in names):return None
    m=[ms[n] for n in names]
    p,a,b=[q['score'] for q in m]
    diff=angle_gap(b['body_angle'],a['body_angle']);dw=angle_gap(b['world_angle'],a['world_angle'])
    def good(s):
        return s['n_positive']==s['periods'] and s['angle_error']<=12 and s['heading_max']<=15 and abs(s['yaw_delta'])<=10
    def shrinks(x,y):return abs(y)<abs(x)-.0002 or abs(y)<.003 and abs(y)<=abs(x)+.0002
    tests=dict(accepted=accepted,physical=all(healthy(q) for q in m),heading=all(good(t) for t in [p,a,b]),
        forward=a['bx']>max(p['bx']+.0002,0) and a['X']>p['X']-.0002 and shrinks(p['bz'],a['bz']),
        side=sign*b['bz']>max(sign*p['bz']+.0002,.008) and sign*b['Z']>max(sign*p['Z']-.0002,0.) and
        shrinks(p['bx'],b['bx']) and b['bx']>=-.003 and b['X']>=-.005 and b['nZ']==b['periods'],
        separation=diff>=25. and dw>=25.,amplitude=min(a['net'],b['net'])>=.015,
        direction=a['mode']=='forward' and b['mode']=='lateral')
    # Keep the launch and all six H cycles visible even when only the last
    # four are scored for selectivity. The 1 mm goal is an independent test.
    from axis_eval18 import row
    complete=[row(q) for q in m]
    summary=[dict(name=v['name'],world_steps=v['world'],min_world=v['min_world'],full_heading=v['max_heading'],
                  yaw_delta=v['yaw_change'],roll=v['roll'],all_mm=v['millimeter'],physical=v['physical']) for v in complete]
    return dict(cases=names,tests=tests,all=all(tests.values()),body=diff,world=dw,
        all_cycles=summary,endpoints_mm=all(v['millimeter'] for v in complete[1:]),
        split=all(v for k,v in tests.items() if k!='direction'),retimed=any(bool(q['recovery']) for q in m),
        deltas=[dict(bx=s['bx']-p['bx'],bz=s['bz']-p['bz'],X=s['X']-p['X'],Z=s['Z']-p['Z']) for s in [a,b]])

def motionplate(ms,names,tag):
    stem='08_motion_'+tag
    saved=cached(stem,audit_files(stem,names))
    if not saved:return
    labels=['共同初形','纵向目标','横向目标']
    level='粗网格 · 前两周期' if tag=='L' else '原网格 · 六周期'
    f=plate('实际轨迹、机体运动方向与偏航','曲线从驱动开始计，圆点为各周期末。左右两幅的位移坐标等比例，数据包含启动过程。',8,'COMSOL   /   '+tag)
    axes=[f.add_axes([.083,.37,.385,.396]),f.add_axes([.55,.37,.385,.396])]
    low=f.add_axes([.083,.182,.852,.131])
    for j,ax in enumerate(axes):
        ax.set_aspect('equal',adjustable='datalim')
        ax.axhline(0,lw=.65,c=NOTE);ax.axvline(0,lw=.65,c=NOTE)
        ax.grid(color=GRID,lw=.55)
        label(f,.083+.467*j,.805,['世界坐标系','逐帧按 PCB 朝向投影'][j],12.7,INK,1)
        ax.set_xlabel('累计 X  /  mm');ax.set_ylabel('累计 Z  /  mm')
    decorate(low);low.set_ylabel('偏航角  /  °')
    low.set_xlabel('驱动周期');low.axhline(0,c=NOTE,lw=.8)
    for j,(n,c) in enumerate(zip(names,[INK,BLUE,TEAL])):
        T=ms[n]['rig']['T'];q=paths(n)[2*T:]
        t=np.arange(len(q))/T
        for ax,(X,Z) in zip(axes,[('X','Z'),('bx','bz')]):
            x=q[X]-q[X][0];z=q[Z]-q[Z][0]
            ax.plot(x,z,c=c,lw=1.15,alpha=.80)
            ax.scatter(x[::T],z[::T],s=22,c=c,lw=.5,ec='white',zorder=4)
        low.plot(t,q['yaw'],c=c,lw=1.3,label=labels[j]+'    '+n)
    low.set_xticks(np.arange(int(t[-1])+1));low.set_xlim(0,t[-1])
    low.legend(ncol=3,frameon=False,loc='upper center',bbox_to_anchor=(.5,1.33),fontsize=9)
    foot(f,'运动方向由净位移确定。偏航由刚件姿态确定。轨迹转弯与机身转向需分别比较。',level)
    export(f,stem);saved()
def conclude(lock,ms,stage):
    ep=read(OUT/'endpoints.json')
    ok=all(v['accepted'] for v in ep.values())
    lo=[lock['base'],ep['A']['name'],ep['B']['name']]
    hi=[lock['ref'],ep['A']['high'],ep['B']['high']]
    doc=['','## 形态差异和验证结论','']
    for b,t in ep.items():
        if not t['accepted']:
            doc.append('**'+b+' 分支没有接受步**，展示'+('共同起点。' if t['name']==lock['base'] else '该分支已测的未接受候选 '+t['name']+'。')+'该分支不能记作优化成功。')
        s=read(OUT/('branch_'+b+'.json'))
        count=Counter(k for row in s['visits'] for v in row if v['role']=='joint' for k in v['reason'])
        if count:doc+=['',b+' 试探未通过的各项次数可重叠。'+'、'.join(f'{k} × {v}' for k,v in count.most_common())+'。']
    geom=bodyplate(lock,ms,lo,ep)
    doc+=['','![真实外形与差分](figures/07_geometry.png)','',
        f"相对初形，A 与 B 的表面 RMS 分别为 {geom[0]['rms_um']:.2f}、{geom[1]['rms_um']:.2f} μm。两者之间为 {geom[2]['rms_um']:.2f} μm，最大局部差为 {geom[2]['peak_um']:.1f} μm。[分材料体积与表面位移](results/geometry.json)"]
    decisions={}
    for tag,names in zip(['L','H'],[lo,hi]):
        label0={'L':'粗网格短程','H':'原网格全程'}[tag]
        check=assessment(ms,names,lock['sign'],ok)
        decisions[tag]=check
        if check is None:
            doc+=['',label0+'三组结果尚不齐全或求解未完成。']
            continue
        motionplate(ms,names,tag)
        doc+=['','### '+label0,'',
           f"端点的机体方向夹角为 {check['body']:.2f}°，世界方向夹角为 {check['world']:.2f}°。均以计分窗口的净位移计算。",'',
           '| 设计 | 机体 X 变化 | 机体 Z 变化 | 世界 X 变化 | 世界 Z 变化 | 机体角 | 偏航峰值 | 模式 |',
           '|---|---:|---:|---:|---:|---:|---:|---|']
        for b,n,d in zip(['A','B'],names[1:],check['deltas']):
            s=ms[n]['score']
            doc.append(f"| {b} · {n} | {d['bx']:+.5f} | {d['bz']:+.5f} | {d['X']:+.5f} | {d['Z']:+.5f} | {s['body_angle']:.2f}° | {s['heading_max']:.2f}° | {s['mode']} |")
        doc+=['','变化相对同级初形，单位为 mm/周期。未通过项为 '+('、'.join([k for k,v in check['tests'].items() if not v]) or '无')+'。','',
              f'![轨迹与偏航](figures/08_motion_{tag}.png)']
        doc+=['','从起步算起的各周期平面净步长如下。方向分离和每周期 1 mm 分开判定。','',
              '| 试件 | 逐周期净步长 mm | 偏航峰值 ° | 最大侧倾 ° | 每步均 ≥1 mm |',
              '|---|---|---:|---:|---|']
        for v in check['all_cycles']:
            series=' / '.join(f'{r:.4f}' for r in v['world_steps'])
            doc.append(f"| {v['name']} | {series} | {v['full_heading']:.2f} | {v['roll']:.2f} | "+('是' if v['all_mm'] else '否')+' |')
        stem='comparison_'+tag
        try:
            animate(names,stem,label0+'    /    '+('共同初形与两条接受路线' if ok else '共同初形与试算候选，含未接受结果'))
            doc+=['',f'[固定世界坐标俯视动画](animation/{stem}.mp4) · [时间、尺度及数据校验](animation/{stem}.json)']
        except Exception as err:
            import traceback
            traceback.print_exc()
            doc+=['','视频生成未完成，轨迹与逐步结果已保存。']
    put(OUT/'decision.json',decisions)
    l,h=decisions['L'],decisions['H']
    doc+=['','### 相同驱动下是否已经实现方向选择','']
    if h and h['all'] and l and l['all']:
        doc+=['两种网格的数值结果都满足前进和横行的区分条件。仍需对步长、接触模型、网格收敛与实物进行复核。']
    elif h and h['split'] and l and l['split']:
        doc+=['两种网格都支持方向分离，尚不足以证明严格横行。']
    elif h and h['split']:
        doc+=['原网格出现方向分离，粗网格未满足同一套条件。不能据此认定跨网格一致。']
    elif l and l['split']:
        doc+=['短程结果出现方向分离，原网格尚未给出一致证据。']
    else:
        doc+=['现有配对未能同时证明两个目标、有效方向分离和姿态约束。不能判作横行成功。']
    if h and l:
        doc+=['','| 配对阶段 | 网格 | 机体 X / Z，前两周期 | 机体 X / Z，后四周期 |','|---|---|---:|---:|']
        for label1,n,m in zip(['初形','A','B'],lo,hi):
            for tag,k in zip(['L','H'],[n,m]):
                s=ms[k]['early'];t=ms[k]['score']
                tail=f"{t['bx']:+.5f} / {t['bz']:+.5f}" if tag=='H' else '—'
                doc.append(f"| {label1} | {tag} | {s['bx']:+.5f} / {s['bz']:+.5f} | {tail} |")
    if any(a and a['retimed'] for a in [l,h]):doc+=['','至少一组内步受非线性重试影响。微小方向差值需要等内步加密复算。']
    doc+=['','[逐项判断](results/decision.json)以同一初形的竖直姿态稳定、实际接受、目标改善与非目标收敛为基础。方向分离要求两坐标系的夹角均至少 25°。小幅进步不等于横行成功。本轮没有实物测量。']
    return doc
