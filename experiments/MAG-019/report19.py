"""Publish measured outcomes only. All sensitivity comparisons keep the same drive and pose."""
from motion19 import *
from validate19 import validate
from pilot19 import response,KEYS
def compile_rows(dest,rr):
    if rr:
        keys=dict.fromkeys(k for r in rr for k in r)
        savecsv(OUT/dest,[{k:r.get(k,'') for k in keys} for r in rr])
def chart(m):
    import art18 as art
    from art18 import plate,foot,decorate,label,BLUE,RED,TEAL,NOTE,INK,export
    art.PIC=HERE/'figures';art.PIC.mkdir(exist_ok=True)
    high=[n for n in ['H0','HA','HB'] if n in m]
    names=high if len(high)>=2 else [n for n in ['P01','P02'] if n in m]
    if len(names)<2:return
    f=plate('共同初形和两支候选分别走向哪里？' if names==high else '相同旋转磁场下，谁能持续向前？',
            '按起转时刻重置质心位移。+X 向前，+Y 向左，+Z 向上。方向、回退和冲击分别报告。',3,'MAG-019  /  COMSOL')
    top=f.add_axes([.092,.204,.39,.51])
    ta=f.add_axes([.585,.534,.352,.183]);roll=f.add_axes([.585,.17,.352,.193])
    for ax in (ta,roll,top):decorate(ax)
    for j,n in enumerate(names):
        c=([NOTE,BLUE,RED] if high and names==high else [BLUE,RED])[j]
        t,T,meta=trajectory(n);v=np.arange(len(t))/T
        dx=t['X']-t['X'][0];dy=t['Z'][0]-t['Z']
        i=meta['root'] if n.startswith('P') else dict(H0='共同初形',HA='纵向候选',HB='横向候选')[n]
        label(f,.072+.288*j,.80,f'{n}    {i}     ΔX  {dx[-1]:+.2f} mm',11,c,1)
        top.plot(v,dx,c=c,lw=1.55);top.plot(v[::T],dx[::T],'o',ms=4,c=c)
        ta.plot(v,dy,c=c,lw=1.55);roll.plot(v,t['yaw'][0]-t['yaw'],c=c,lw=1.6)
    for ax,h in [(top,'前进 ΔX  /  mm'),(ta,'左移 ΔY  /  mm'),(roll,'偏航变化  /  °')]:
        ax.set_ylabel(h);ax.set_xlabel('驱动周期')
        ax.set_xlim(0,v[-1]);ax.set_xticks(np.arange(0,v[-1]+1,1))
    foot(f,'圆点表示每周期结束时刻。计时不含静磁预加载。初筛短程不代表持续步态。','原网格  /  6 周期' if names==high else '粗网格  /  2 周期')
    export(f,'03_high' if names==high else '03_first')
def separated(a,b,keys):
    u,v=[np.array([r[k] for k in keys],dtype=float) for r in (a,b)]
    if min(np.linalg.norm(u),np.linalg.norm(v))<1.e-8:return None
    return float(np.degrees(np.arctan2(abs(u[0]*v[1]-u[1]*v[0]),u@v)))

def paired(d,ch):
    if 'H0' not in d or not (ch/'parents.json').exists():return []
    pair=[('H0',read(ch/'parents.json')[0]['name'])]
    if (ch/'endpoints.json').exists():
        pair += [(z['spec']['name'],z['from_low']) for z in read(ch/'endpoints.json')]
    doc=['','## 网格与时间窗分别比较','',
         '每格为机体前 / 左净移动，单位 mm/周期。第一、二列从同一时刻比较网格，第三、四列比较同一原网格在时间上的变化。','',
         '|配对|L 第 1–4 步|H 第 1–4 步|H 第 3–4 步|H 第 5–6 步|','|---|---:|---:|---:|---:|']
    out=[]
    for high,low in pair:
        if high not in d or low not in d:continue
        hl,ll=[read(INDEX/(n+'.json'))['spec'] for n in (high,low)]
        for key in ('rig','root','pose','hashes','solver','step_ms','readout_ms'):
            if hl[key]!=ll[key]:raise ValueError(f'Unmatched {key} for {high} and {low}')
        vals=[]
        for n,start,end in [(low,0,4),(high,0,4),(low,2,4),(high,2,4),(high,4,6)]:
            t,T,_=trajectory(n);r=motion(t[start*T:end*T+1],T)
            out.append(dict(endpoint=high,source=n,first_step=start+1,last_step=end,**r))
            if not (n==low and start==2):vals.append(f"{r['forward']:+.3f} / {r['left']:+.3f}")
        doc.append('|'+f'{low} ↔ {high}|'+'|'.join(vals)+'|')
    compile_rows('paired.csv',out)
    doc+=['','[逐窗明细](results/paired.csv) 同一求解体系的配对复核不构成实物验证。']
    return doc

def report(stage):
    validate()
    names=[p.stem for p in sorted(MET.glob('*.json'))]
    m={n:read(MET/(n+'.json')) for n in names}
    d={};caps=[];rr=[]
    for n in names:
        if not m[n]['solved']:continue
        a,s=analyse(n);rr+=a;caps+=s;d[n]=a[:2]
    compile_rows('motion.csv',rr);compile_rows('probe_sensitivity.csv',caps)
    try:chart(d)
    except Exception as e:print('optional plot',repr(e))
    from diagnostics19 import sensitivity
    linecheck=sensitivity()
    doc=['# MAG-019　COMSOL 先导试验进度','',f'阶段 {stage}。已归档 {len(names)} 次原生运行，其中 {len(d)} 次具有可复核轨迹。','',
         '[研究计划](IROS.md) · [逐步和分窗结果](results/motion.csv) · [读数灵敏度](results/probe_sensitivity.csv) · [输入](results/native/) · [判据及恢复](RUN.md)','',
         'L2 为粗网格两步，L4 为粗网格四步，H6 为原网格六步。下表 ΔX 和 ΔY 为起转后的地面合计，方向为前和左。后段按 L2 的第二步、L4 的第 3–4 步及 H6 的第 3–6 步统计，分开报告世界前向与机体前、左净位移。所有距离单位为 mm。','',
         '|案例|初形|网格|球心 X / 深度 / 周期 ms|ΔX / ΔY|后段每步 X / 机体前 / 左|前进占路程|偏航变化|侧倾峰值|冲击倍数|有效覆盖|风险或失败|',
         '|---|---|---|---|---:|---:|---:|---:|---:|---:|---:|---|']
    for n in names:
        z=m[n];r=z['rig'];issue=' '.join(z['fail']) or '—'
        prefix=f'|[{n}](results/metrics/{n}.json)|{z["root"]}|{z["level"]}{read(INDEX/(n+".json"))["spec"]["driven"]}|{r["x"]} / {r["h"]} / {r["T"]}|'
        if n not in d:doc.append(prefix+'—|—|—|—|—|—|—|'+issue+'|');continue
        a,b=d[n]
        doc.append(prefix+f'{a["X"]:+.3f} / {a["Y"]:+.3f}|{b["world_x"]:+.3f} / {b["forward"]:+.3f} / {b["left"]:+.3f}|{a["Ex"]:.1%}|{a["yaw"]:+.2f}°|{a["roll"]:.2f}°|{a["peak"]:.2f}|{a["coverage"]:.3f}|{issue}|')
    doc+=['','风险标签与是否保留用于探索分开。检查时间步与每毫秒输出后，只将通过完整性检查的轨迹纳入。读数为几何代理值，没有进行传感器测量。','']
    if d:
        doc+=['## 逐步检查','',
              '净步长按世界平面位移模长判定。前后摆幅是各圈扣除端点连线后 X 峰峰值的最大值，支撑丢失取起转后的最长连续近零法向力时长。俯仰只统计起转后的运动。','',
              '|案例|逐圈 X 净位移 mm|最短净步长 mm|毫米级圈数|最大前后摆幅 mm|俯仰峰值|支撑丢失 ms|',
              '|---|---|---:|---:|---:|---:|---:|']
        for n,(r,late) in d.items():
            cycles=' / '.join(f"{a['X']:+.2f}" for a in rr if a['name']==n and a['window'].startswith('cycle'))
            doc.append(f'|{n}|{cycles}|{r["min_net"]:.3f}|{r["passed_mm"]}/{r["steps"]}|{r["residual_X"]:.3f}|{r["pitch"]:.2f}°|{m[n]["flight_ms"]}|')
        doc+=['']
    for nm,tag in [('03_first','第一对同场试算'),('04_coverage','第一对几何覆盖'),('03_high','原网格复核')]:
        if (HERE/f'figures/{nm}.png').exists():doc+=['',f'![{tag}](figures/{nm}.png)']
    ch=OUT/'choices'
    if (ch/'parents.json').exists():
        n=read(ch/'parents.json')[0]['name'];plan=read(PLAN/(n+'.json'))
        doc+=['',f'选择 {n}（{plan["root"]}）作为探索起点。[各候选排序](results/choices/parents.json)']
    if (ch/'proposals.json').exists():
        g=read(ch/'slopes.json');u=g['parent'];pred=[]
        doc+=['',f'四维形态扰动矩阵的秩为 {g["rank"]}，纵横机体梯度余弦为 {g["cos_XY"]:.4f}。预测与实测变化以 {u} 的粗网格四周期结果为基准。[响应矩阵](results/choices/slopes.json)','',
         '|路线|实算编号|三表面 RMS μm|预测机体前 / 左变化|实测机体前 / 左变化|','|---|---|---:|---:|---:|']
        for e in read(ch/'proposals.json'):
            k=e['source'];y=e['predicted_change']
            a=response(k)-response(u) if k in d else None
            actual='未取得' if a is None else f'{a[0]:+.3f} / {a[1]:+.3f}'
            doc.append(f'|{e["role"]}|{k}|{e["overall_rms_um"]:.1f}|{y[0]:+.3f} / {y[1]:+.3f}|{actual}|')
            if a is not None:
                for i,b in enumerate(KEYS):pred.append(dict(route=e['role'],case=k,metric=b,predicted=y[i],actual=a[i]))
        compile_rows('predicted.csv',pred)
        doc+=['','F 只按纵向增量走，A 和 B 加入修正，S 同时考虑巡检窗口。同一编号表示复用一次相同的试算。两条 M 为初形的异磁向参照。']
    if (ch/'endpoints.json').exists():
        doc+=['','## 原网格决策','']
        for row in read(ch/'endpoints.json'):
            n=row['spec']['name']
            doc.append(f'- {n} 来自 {row["from_low"]}，'+('直接梯度提案。' if row['direct'] else '由粗网格探针或其他路线替补，不计为梯度预测命中。'))
        if all(n in d for n in ('H0','HA','HB')):
            p,a,b=[d[n][1] for n in ('H0','HA','HB')]
            success={}
            for n,late,k in [('HA',a,0),('HB',b,1)]:
                allr=d[n][0];sl=analyse(n)[0][-4:]
                fw='forward' if k==0 else 'left';other='left' if k==0 else 'forward'
                goal='world_x' if k==0 else 'world_y'
                success[n]=dict(no_physics_flags=not m[n]['fail'],orientation=allr['heading']<=15 and abs(allr['yaw'])<=10 and m[n]['score']['angle_error']<=12,
                     consistent=all(min(u[fw],u[goal])>0 for u in sl),all_mm=allr['passed_mm']==6,
                     ratio=late[fw]>2*abs(late[other]) and late[goal]>2*abs(late['world_y' if not k else 'world_x']),
                     improved=late[fw]>p[fw],cross=abs(late[other])<=max(.12,abs(p[other])),eff=late['Ex' if not k else 'Ey']>=.25)
                bad=[v for v,s in success[n].items() if not s]
                doc.append(f'- {n} 后四步目标机体净移动变化 {late[fw]-p[fw]:+.3f} mm/周期。'+('未通过 '+', '.join(bad)+'。' if bad else '通过本先导运动筛查，仍需扰动和实物复验。'))
            world=separated(a,b,('world_x','world_y'));body=separated(a,b,('forward','left'))
            both=all(all(val.values()) for val in success.values())
            ok=both and all(z is not None and z>=45 for z in (world,body)) and not m['H0']['fail']
            success['separation']=dict(world_deg=world,body_deg=body,passed=ok,reference_flags=m['H0']['fail'])
            put(OUT/'verdict.json',success)
            deg=lambda x:'未定义' if x is None else f'{x:.2f}°'
            doc+=['',f'后四圈方向夹角在世界系为 {deg(world)}，在机体系为 {deg(body)}。'+
                  ('通过本批名义方向分离筛查。' if ok else '尚不能确认稳定方向分离。')]
            if m['H0']['fail']:doc+=['','共同初形存在物理风险标签，端点仅作探索。']
            doc+=['','[逐项判定](results/verdict.json)。单个名义位置和少数充磁对照不能证明跨环境优势。']
    doc+=paired(d,ch)
    doc+=['','## 测量方向和取样敏感性','',
          '在同一段 PCB 中心轨迹上，只把计算用的光线调成竖直，检验结果对姿态的敏感性。两列都评价从各自起点起前方 30 mm 的固定条带，单位 mm。没有模拟稳定云台或真实读码。','',
          '|案例|跟随 PCB 法线|假设始终竖直|','|---|---:|---:|']
    for n in sorted(d):
        cov={v['ray']:v['coverage'] for v in linecheck if v['batch']=='MAG019' and v['name']==n and v['span']=='strip_30mm'}
        if cov:doc.append(f'|{n}|{cov["pcb"]:.3f}|{cov["ideal_vertical"]:.3f}|')
    doc+=['','[方向敏感性](results/sightline.csv) · [取样间隔复算](results/temporal_sampling.csv) · [固定探头倾角](results/mounting.csv)。密集输出用于保留周期内的反向运动。']
    write(HERE/'STATUS.md','\n'.join(doc)+'\n')
if __name__=='__main__':report(sys.argv[1] if len(sys.argv)>1 else 'progress')
