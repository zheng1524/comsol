"""Living report for COMSOL working distances, recomputed from individual driven cycles."""
from height18 import OPT,TRACK,index,load_scores,save_tables,margin,vertical,around
from art18 import *
from evidence18 import cached
def good_rows(pool):return [v for v in pool.values() if v['solved']]
def quality(v):
    if not v['solved']:return '未完成'
    if not v['physical']:return '物理筛选未过'
    if not v['repeatable']:return '重复性或姿态未过'
    if not v['millimeter']:return '最短步不足'
    return '单点合格'
def winner(pool):
    winners=vertical(pool)
    if winners:return pool[winners[0]]
    return max(good_rows(pool),key=margin,default=None)
def show_numbers(r):
    if not r['solved']:return '—'
    return ' / '.join(f'{v:.3f}' for v in r['world'])
def report_height(allmetrics):
    ds=load_scores()
    assert all(r['name'] in allmetrics for r in ds.values())
    stats=save_tables(ds)
    low=index(ds,'L');high=index(ds,'H')
    compare={lev:[around(pool,key) for key in vertical(pool)] for lev,pool in [('L',low),('H',high)]}
    put(OUT/'height_neighbors.json',compare)
    state=read(TRACK) if TRACK.exists() else {}
    nL=stats['L']['solved'];nH=stats['H']['solved']
    locations=vertical(low);confirm=vertical(high)
    tested=len([n for n in ds if n.startswith('W')]);full=len([n for n in ds if n.startswith('V')])
    if confirm:
        k,h=confirm[0]
        statement=f'原网格在 h = {h-1}、{h}、{h+1} mm 的三点均满足六周期条件。初形 {k[0]}，球心 X/Z = {k[1]}/{k[2]} mm，周期 {k[3]} ms。只验证了这些离散点。'
    elif locations:
        k,h=locations[0]
        statement=f'短程出现候选，h = {h-1}、{h}、{h+1} mm，初形 {k[0]}，球心 X/Z = {k[1]}/{k[2]} mm，周期 {k[3]} ms。尚无原网格三点均通过的证据。'
    elif stats['L']['candidates']:
        statement='发现符合单点步长与姿态要求的短程候选，还没有三点同时满足邻域要求。'
    else:
        statement='尚未找到同时满足毫米级步长与重复性筛选的工作高度。'
    top=['','## 优先任务　稳定的毫米级运动','',f'**{statement}**','',
        f'已核对 {nL} 个粗网格、{nH} 个原网格算例，其中新增工作高度试验 {tested} 个短程、{full} 个全程。旧候选形态更新暂停。对每个驱动周期分别计算世界坐标质心净位移的长度，任意方向均可，第一步也计入。','',
        '[逐项判断和邻域变化](results/working_height.md) · [逐周期向量](results/height_cycles.csv) · [全部工况](results/working_height.csv) · [方法与恢复](RUN.md)','',
        '![工作高度与逐周期净位移](figures/12_height.png)']
    if state.get('finished'):top+=['','本次有界搜索已结束，未自动恢复形态更新。']
    elif state.get('current',{}).get('batch'):
        names=', '.join(q[0] for q in state['current']['batch'])
        top+=['','本次报告记录的下一批为 '+names+'。启动与结束时刻见本机控制器。']
    for lev in ('L','H'):
        targets=[a for a in stats[lev]['neighborhoods'] if a.get('targets') and not a['qualified']]
        if targets:top+=['',lev+' 另有只通过两项空间与步长条件的组合，未通过附加筛选。'+ '、'.join('/'.join(v['names']) for v in targets)+'。']
    detail=['# 工作高度试验','',statement,'',
        '球心为 (X, −h, Z) mm，地面在 Y = 0，球半径 25 mm。这里的工作高度 h 并非球面到磁芯的最近距离。净位移取同相位端点的平面距离，单位 mm。报告保留机体坐标的 X 和 Z 分量，负 X 为后退。侧向净移动可能包含场梯度引起的侧滑，不直接解释为步态。','',
        '每个驱动周期都要达到 1 mm。每个工况另做时间重复性、姿态和接触检查。规定中心上下各 1 mm，初形、角度、水平位置和周期不变，邻点逐周期相对中心步长变化不超过 20%，方向变化不超过 15°。这是本轮的工程筛选标准，未标定为实物极限。','',
        '![运动范围](../figures/12_height.png)','']
    for lev,pool in [('L',low),('H',high)]:
        v=stats[lev]
        detail+=['','## '+('短程前两周期' if lev=='L' else '原网格六个驱动周期'),'',
        f"完成 {v['solved']} 个。每步至少 1 mm 的算例为 "+('、'.join(v['min_1mm']) or '无')+'。同时满足单点约束的算例为 '+('、'.join(v['candidates']) or '无')+'。','',
        '| 编号 | 初形 | h / X / Z | T ms | 每周期净位移 | 机体 X / Z 均值 | 最大跨周期方向差 ° | 峰值 / 自重 | 结论 |',
        '|---|---|---|---:|---|---:|---:|---:|---|']
        for r in sorted(pool.values(),key=margin,reverse=True):
            left=f"| [{r['name']}](metrics/{r['name']}.json) | {r['root']} | {r['h']} / {r['x']} / {r['z']} | {r['T']} | "
            if not r['solved']:detail.append(left+'— | — | — | — | 未完成 |');continue
            detail.append(left+show_numbers(r)+f" | {r['bx']:+.4f} / {r['bz']:+.4f} | {r['swing']:.2f} | {r['peak']:.2f} | {quality(r)} |")
        detail+=['','### 同一工况上下各偏移 1 mm','']
        if not v['neighborhoods']:detail+=['还没有完整的三点序列。']
        for a in v['neighborhoods']:
            txt='、'.join(a['names'])+f"　中心 h = {a['center']} mm。"
            if not a['observed']:detail+=['',txt+'有求解未完成。'];continue
            detail+=['',txt+f"最短一步 {a['minimum']:.4f} mm，邻点与中心逐周期最大步长相对差 {a['max_fraction']:.1%}，方向最大变化 {a['max_angle']:.2f}°。"+('通过。' if a['qualified'] else ('两项距离目标达到，但附加的运动或物理筛选未过。' if a['targets'] else '未通过全部条件。'))]
        for a in compare[lev]:
            detail+=['',f"以 {a['center']} 为中心，六个坐标轴邻点中已测 {a['tested']} 个，通过 {a['passes']} 个。"]
            for v0 in a['neighbors']:
                if v0['measured'] and 'dist_fraction' in v0:
                    detail+=[f"- {v0['axis']}{v0['delta']:+d} mm，{v0['case']}，最大步长差 {v0['dist_fraction']:.1%}，最大方向差 {v0['angle_deg']:.2f}°。"+('通过。' if v0['qualified'] else '未通过。')]
    detail+=['','[空间测试明细](height_windows.json) · [三个坐标方向](height_neighbors.json) · [逐周期轨迹](height_cycles.csv) · [计算定义](../RUN.md)']
    write(OUT/'working_height.md','\n'.join(detail)+'\n')
    draw_height(low,high)
    return top
def draw_height(low,high):
    name='12_height'
    save=cached(name,[sha(Path(__file__)),sha(OUT/'working_height.csv'),sha(OUT/'height_windows.json')])
    if not save:return
    f=plate('每一步都能走到 1 mm 吗？','取各驱动周期的质心净位移长度，第一步也计入。符号颜色表示接触、姿态及重复性。不同偏置和周期单独标点。',12,'MAG-018    /    COMSOL')
    label(f,.066,.793,'各工况最短的一步',13.6,INK,1)
    label(f,.547,.793,'同一工况的最短步与最长步',13.6,INK,1)
    def col(v):
        return RED if not v['physical'] else NOTE if not v['repeatable'] else TEAL if v['millimeter'] else BLUE
    a=f.add_axes([.098,.225,.354,.454])
    a.set_yscale('log');a.set_ylim(.015,7.8);a.set_xlim(62.8,97)
    a.set_xticks([65,70,75,80,85,90,95]);a.set_yticks([.02,.05,.1,.2,.5,1,2,5]);a.set_yticklabels(['0.02','0.05','0.1','0.2','0.5','1','2','5'])
    a.yaxis.set_minor_locator(mpl.ticker.NullLocator())
    a.set_ylabel('最短周期净位移   /   mm（对数刻度）',labelpad=7);a.set_xlabel('球心距地面 h   /   mm',labelpad=8)
    decorate(a);a.axhline(1,lw=1.3,c=INK,ls=(0,(4,3)))
    for p in [low,high]:
        for v in sorted(good_rows(p),key=margin):
            a.scatter(v['h'],v['min_world'],s=58 if p is low else 80,marker='o' if p is low else 'D',c=col(v),edgecolor='white',lw=.8,zorder=4,alpha=.90)
    label(f,.069,.73,'圆点   粗网格        菱形   原网格',10,NOTE)
    label(f,.547,.73,'各点均按同一相位计量，横线表示周期间范围',10,NOTE)
    selected=[]
    def pick(v):
        if v and v.get('solved') and v not in selected and len(selected)<7:selected.append(v)
    for p in (high,low):
        valid=vertical(p)
        if valid:
            k,h=valid[0]
            for d in (-1,0,1):pick(p[k,h+d])
        elif p is high:
            for v in sorted([x for x in p.values() if x['name'].startswith('V')],key=margin,reverse=True)[:1]:pick(v)
    fresh=sorted([v for v in good_rows(low) if v['name'].startswith('W')],key=margin,reverse=True)
    for v in fresh[:3]:pick(v)
    for n in ['L15','L17','L08','L09','H14','L20','L18']:
        pick(next((r for r in list(low.values())+list(high.values()) if r['name']==n),None))
    b=f.add_axes([.627,.225,.300,.454]);b.spines['bottom'].set_visible(True);b.set_axisbelow(True)
    cap=max(1.24,max(o['max_world'] for o in selected)*1.14)
    b.set_xlim(0,cap);b.set_ylim(-.5,len(selected)-.5);b.set_xlabel('每周期净位移  /  mm',labelpad=8)
    b.set_yticks(range(len(selected)));b.set_yticklabels([f"{v['name']}    {v['h']} mm" for v in selected],fontsize=9.8)
    b.grid(axis='x',color=GRID,lw=.65);b.axvline(1,c=INK,ls=(0,(4,3)),lw=1.15)
    b.invert_yaxis()
    for j,v in enumerate(selected):
        x,y=v['min_world'],v['max_world'];c=col(v)
        b.plot([x,y],[j,j],color=c,lw=2.4)
        b.scatter([x,y],[j,j],s=43,facecolors=[c,'white'],edgecolor=c,lw=1.4,zorder=4)
        b.annotate(f'{x:.3f}',(x if x>.20*cap else y,j),xytext=(-10 if x>.20*cap else 10,0),textcoords='offset points',
            ha='right' if x>.20*cap else 'left',va='center',color=c,weight='bold',fontsize=9.1,bbox=dict(fc='white',ec='none',alpha=.90,pad=.5))
    for x,c,txt in [(.085,TEAL,'单点达标'),(.272,BLUE,'步长不足'),(.461,NOTE,'重复性或姿态未过'),(.712,RED,'物理筛选未过')]:
        label(f,x,.127,'●  '+txt,10,c,1)
    foot(f,'虚线标示 1 mm。单点达标后仍需原位及相邻位置的复核。每组的 X、Z 偏置、周期与逐步数据见配套表。','固定球磁体  ·  直径 50 mm')
    export(f,name);save()
