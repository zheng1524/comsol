"""Refresh audited results without replacing a held parent with an untested proposal."""
from search21 import *
import subprocess,traceback,math
def datafiles():
    names=list(REF)+[p.stem for p in sorted(MET.glob('*.json'))]
    rows=[];ok={}
    for n in names:
        if not solved(n):continue
        v=checkpoint(n);r=get(n)
        ok[n]=dict(sha=r['trace_sha'],physical=physical(n),fail=r['fail'],hashes=spec(n)['spec']['hashes'])
        for tag,fields in v.items():
            rows.append(dict(name=n,window=tag,level=r['level'],physical=physical(n),
                  flags=' '.join(r['fail']),**fields))
    savecsv(B/'motion.csv',rows)
    put(B/'audit.json',ok)
    return names
def values(n):
    f=summary(n)['full'];a=summary(n)['late']
    return (f"{a['forward']:.3f} | {a['left']:+.3f} | {a['world_x']:.3f} | {a['world_y']:+.3f} | "
            f"{a['jitter']:.3f} | {f['yaw']:+.2f} | {f['peak']:.2f} | {f['zero_run']} |")
def headline():
    return ['|工况|机体前|机体左|世界 X|世界 Y|板面摆角 °|偏航 °|力峰值|近零 ms|',
            '|---|---:|---:|---:|---:|---:|---:|---:|---:|']
def forward_floor(n):
    a=summary(n)['late']
    return min(a['forward'],a['world_x'])
def comparison(n,base):
    a=summary(n)['late'];s=summary(base)['late']
    return dict(case=n,baseline=base,pct_progress=100*forward_floor(n)/forward_floor(base),
                pct_body_forward=100*(a['forward']/s['forward']-1),
                body_angle=math.degrees(math.atan2(a['left'],a['forward'])),
                world_angle=math.degrees(math.atan2(a['world_y'],a['world_x'])),
                pct_jitter=100*(a['jitter']/s['jitter']-1),
                X=summary(n)['full']['X'],jitter=a['jitter'],tilt=a['tilt'])
def preview():
    # A diagnostic on a frozen common pool. No writes to choices or parents.
    g=read(DATA/'00_probes.json')
    if len(g['pairs'])!=D or not all(physical(r['name']) for r in items(g)):return []
    decisions={b:choose('LC',b,g,[]) for b in BR}
    picked={b:r['selected'] for b,r in decisions.items()}
    rows=[comparison(n,'LC') for n in ['LC']+[r['name'] for r in items(g)]]
    put(B/'shared_screen.json',dict(stage='pre_update',round_decision=False,
        scores=decisions,comparisons=rows))
    a,b,c=[comparison(picked[k],'LC') for k in BR]
    raw=min(rows[1:],key=lambda x:x['jitter'])
    lines=['','### 共用试件预选 · 正式更新前','',
           '只在同一批十个正负试件中按各分支原有约束和得分预选。不计作第一轮接受或独立验证。位置与速度均源于 COMSOL。','',
           *headline(),'|初形 LC|'+values('LC')]
    for branch,n in picked.items():lines.append(f'|{branch} {n}|'+values(n))
    lines+=['',f"- A 的后两圈机体推进变化 {a['pct_body_forward']:+.2f}%，四圈累计 X 变化 {a['X']-rows[0]['X']:+.3f} mm。",
        f"- B 的后两圈机体与世界运动方向分别为 {b['body_angle']:+.2f}° 和 {b['world_angle']:+.2f}°。0° 向前，+90° 向左。",
        f"- C 保留 {c['pct_progress']:.2f}% 推进，板面摆角变化 {c['pct_jitter']:+.2f}%。仅按摆角选择的 {raw['case']} 保留 {raw['pct_progress']:.2f}% 推进，摆角变化 {raw['pct_jitter']:+.2f}%。",'',
        '[预选依据与全部得分](results/shared_screen.json)']
    meta=HERE/'animation/shared.json'
    if meta.exists() and [r['id'] for r in read(meta)['runs']]==['LC',*picked.values()]:
        lines+=['','![初形与三支预选试件，四圈同步回放](animation/shared.gif)','',
                '[同步回放 MP4](animation/shared.mp4) · [节点来源和哈希](animation/shared.json)']
    return lines
def endpoint(n,b):
    if not solved(n):return '未解出完整轨迹'
    f=summary(n)['full'];w=summary(n)['late'];ref=summary('HC')['late']
    ratio=min(w['forward'],w['world_x'])/max(1.e-8,min(ref['forward'],ref['world_x']))
    status='通过本轮改善检查' if admissible(n,'HC',b) and benefit(n,b)>benefit('HC',b) else '未通过本轮改善检查'
    if n=='HC':status='没有接受新候选，留在初形'
    elif not physical(n):status='有物理或姿态告警，不作有效改善'
    v=comparison(n,'HC')
    if b=='A':
        return f"{status}。机体前进变化 {w['forward']-ref['forward']:+.3f} mm/圈（{v['pct_body_forward']:+.2f}%），六圈累计 X 为 {f['X']:.3f} mm，机体左移 {w['left']:+.3f} mm/圈。"
    if b=='B':
        angle=math.degrees(math.atan2(w['left'],w['forward']))
        world=math.degrees(math.atan2(w['world_y'],w['world_x']))
        cycles=[summary(n)['c'+str(i)] for i in range(3,7)]
        lateral=all(r['left']>0 and r['world_y']>0 and r['min_net']>=1 for r in cycles)
        true=(lateral and min(w['left'],w['world_y'])>=2*max(abs(w['forward']),abs(w['world_x'])) and
              f['heading']<=12 and abs(f['yaw'])<=10 and abs(world-angle)<12 and physical(n))
        label='满足本轮横行定义' if true else '未达到稳定横行'
        return f"{status}。机体运动方向 {angle:+.2f}°，世界方向 {world:+.2f}°，{label}。"
    return f"{status}。后段前进保留 {100*ratio:.2f}%，板面摆角变化 {w['jitter']-ref['jitter']:+.3f}°（{v['pct_jitter']:+.2f}%），均方根倾角由 {ref['tilt']:.3f}° 变为 {w['tilt']:.3f}°。"
def paired_effect(b,n,ref,window):
    s=summary(n)[window];r=summary(ref)[window]
    assert spec(n)['spec']['level']==spec(ref)['spec']['level'] and s['steps']==r['steps']
    return dict(branch=b,case=n,reference=ref,cycles='3–'+str(2+s['steps']),
        level=spec(ref)['spec']['level'],body_forward=s['forward'],body_left=s['left'],
        world_X=s['world_x'],world_Y=s['world_y'],delta_forward=s['forward']-r['forward'],
        delta_left=s['left']-r['left'],forward_change_pct=100*(s['forward']/r['forward']-1),
        forward_kept_pct=100*min(s['forward'],s['world_x'])/min(r['forward'],r['world_x']),
        board_jitter_deg=s['jitter'],board_change_pct=100*(s['jitter']/r['jitter']-1),
        board_tilt_rms_deg=s['tilt'],body_direction_deg=math.degrees(math.atan2(s['left'],s['forward'])),
        world_direction_deg=math.degrees(math.atan2(s['world_y'],s['world_x'])),
        physical_full=physical(n),flags=' '.join(get(n)['fail']))
def final_overview():
    ep=read(DATA/'endpoints.json')
    low,high=ep['low'],ep['high']
    if set(high)!=set(BR) or not all(solved(n) for n in high.values()):
        return ['','部分终点缺完整轨迹，见下方各支记录。']
    assert low==read(DATA/'round3.json')['parents']
    for b in BR:
        ls,hs=spec(low[b])['spec'],spec(high[b])['spec']
        assert ls['hashes']==hs['hashes']==read(B/'design'/f'{b}3.json')['hashes']
        assert ls['pose']==hs['pose']==POSE and ls['rig']==hs['rig']==RIG
        assert ls['level']=='L' and hs['level']=='H' and ls['driven']==4 and hs['driven']==6
    out=['','## 三个终点的六周期验证','',
        '以原网格 K1 为对照。累计位移从起转计至 720 ms，机体前进、左移和 PCB 摆角取第 3–6 圈。正 X 向前，正 Y 向左，正 Z 向上。','',
        '|构型|累计 X / mm|累计 Y / mm|前进 / mm 每圈|左移 / mm 每圈|偏航变化|PCB 摆角|支撑峰值 / 自重|',
        '|---|---:|---:|---:|---:|---:|---:|---:|']
    for b,n in [('初形','HC')]+list(high.items()):
        f,a=summary(n)['full'],summary(n)['late']
        out.append(f"|{b} {n}|{f['X']:.3f}|{f['Y']:+.3f}|{a['forward']:.3f}|{a['left']:+.3f}|{f['yaw']:+.2f}°|{a['jitter']:.3f}°|{f['peak']:.2f}|")
    for b in BR:out+=['',f'**{b}**　'+endpoint(high[b],b)]
    flags=[f"{n}（{', '.join(get(n)['fail']) or '姿态或支撑异常'}）" for n in dict.fromkeys(['HC',*high.values()]) if not physical(n)]
    if flags:out+=['','全程筛查告警涉及 '+ '、'.join(flags)+'。impact 表示支撑峰值超过自重的 9 倍。']
    m=HERE/'animation/validated.json'
    if m.is_file():
        movie=read(m)
        assert [v['id'] for v in movie['runs']]==['HC']+[high[b] for b in BR]
        assert movie['cycles']==6 and movie['field_period_ms']==120 and movie['playback_slowdown']==10
        for k in ('gif','mp4'):assert sha(m.with_suffix('.'+k))==movie[k]['sha']
        for row in movie['runs']:
            assert row['source']['trace_sha']==get(row['id'])['trace_sha']
        out+=['','![初形与三个终点的六周期同步回放](animation/validated.gif)','',
            '[高清 MP4](animation/validated.mp4) · [节点与轨迹来源](animation/validated.json) · [粗网格第三轮](animation/round3.gif)','',
            '各行使用同一时轴、视角和比例。右侧读数为近 6 ms 内 PCB 法线的最大夹角，表中为后段所有完整窗口的第 90 百分位。']
    if (HERE/'animation/com_high.gif').is_file():
        out+=['','### 三轴质心运动','',
            '以每台机器人起转时刻的质心为零点。三行曲线采用不同纵轴，右上俯视图保持 X 与 Y 等比例。Z 表示质心的高度变化，是否失去地面支撑另看支撑力。右下角把 B 的世界 Y 和逐毫秒投影的机体左移放在同一标尺上。','',
            '![高精度质心分解](animation/com_high.gif)','',
            '[高清静帧](animation/com_high.png) · [1 ms 数据](results/com_high.csv) · [粗网格对照](animation/com_low.gif)']
    out+=['','### 对齐时间窗后的网格比较','',
       '各值均与对应网格、同一时间段的初形比较。前两列只改变网格，后两列显示延长观察时间的影响。','',
       '|指标|粗网格第 3–4 圈|原网格第 3–4 圈|原网格第 3–6 圈|','|---|---:|---:|---:|']
    paired={b:[paired_effect(b,low[b],'LC','common'),paired_effect(b,high[b],'HC','common'),
               paired_effect(b,high[b],'HC','late')] for b in BR}
    savecsv(B/'validation.csv',[r for b in BR for r in paired[b]])
    for b,k,label,fmt in [('A','forward_change_pct','A 机体推进变化','+.2f'),
                           ('B','delta_left','B 机体左移变化，mm/圈','+.3f'),
                           ('C','forward_kept_pct','C 推进保留率','.2f'),
                           ('C','board_change_pct','C 板面摆角变化','+.2f')]:
        out.append('|'+label+'|'+'|'.join(format(r[k],fmt)+('' if b=='B' else '%') for r in paired[b])+'|')
    out+=['','[同网格配对数据](results/validation.csv) · [逐圈原始指标](results/motion.csv)','',
        '稳定横行要求后四圈每圈的机体与世界左移均为正，净运动每圈至少 1 mm，两系的较小平均左移至少为较大绝对前进的两倍，并通过航向、姿态与物理检查。C 取机体前进与世界 X 均值中较小者计算推进保留率。']
    return out
def status(stage,names):
    valid=[n for n in names if n not in REF and solved(n)]
    outstanding=[p.stem for p in sorted(PLAN.glob('*.json')) if not (MET/p.name).exists()]
    out=['# K1 单机三分支进度','',f"更新于 {stamp()}。已解出 {len(valid)} 份新轨迹，含原网格 {sum(get(n)['level']=='H' for n in valid)} 份。求解或审计失败 {len(names)-2-len(valid)} 份。"]
    if outstanding:
        out+=['','已有输入、待完成的案例为 '+ '、'.join(outstanding)+'。']
    if (DATA/'round1.json').exists():out+=['','[各轮保留设计](results/design/)']
    if stage=='final':
        out[0]='# K1 单机三分支形态更新与六周期 COMSOL 验证'
        if (HERE/'K1.html').is_file():
            out+=['','[交互回放](K1.html)　下载后与 animation 目录放在一起，用浏览器打开。可拖动时间轴、切换网格和机体分量，也可直接查看相对初形的差值。']
        out+=final_overview()
        out+=['','## 基线与粗网格更新过程']
    out+=['','[实验定义](README.md) · [逐圈记录](results/motion.csv) · [原生输入](results/native/) · [选择记录](results/choices/) · [初形参数](../results/design/K1.json)','',
         '运动和板面摆角取第 3 圈至末圈。位移单位为 mm/圈。偏航为全程净变化。力峰值为支撑力除以自重，近零为最长连续近零支撑。粗网格四圈和原网格六圈使用各自初形为基线。','',*headline()]
    for n in REF:out.append(f'|{n}|'+values(n))
    hc=summary('HC')
    out+=['',f"初形 HC 六圈累计 X 为 {hc['full']['X']:.3f} mm。第 3–6 圈推进的 90% 为 {0.90*forward_floor('HC'):.3f} mm/圈，板面摆角为 {hc['late']['jitter']:.3f}°。"]
    if 'impact' in get('HC')['fail']:
        out+=['',f"HC 峰值支撑力为自重的 {hc['full']['peak']:.3f} 倍，超过 9 倍筛查值。保留该基线作同网格对照，单独标记接触冲击告警。"]
    out+=['','[初形原网格六圈动图](../animation/selected.gif)']
    out+=preview()
    if all(solved(n) for n in ['G0p','G0m']):
        group=read(DATA/'00_probes.json');group['pairs']=group['pairs'][:1]
        fit=model(group)
        put(DATA/'first_pair.json',fit)
        d=fit['measured']['G0']
        out+=['','### 第一对正负扰动','',
          f"LC、G0p、G0m 的四圈 X 分别为 {summary('LC')['full']['X']:.3f}、{summary('G0p')['full']['X']:.3f}、{summary('G0m')['full']['X']:.3f} mm。后两圈机体前进的中点漂移与半差之比为 {d['relative_curvature'][0]:.3f}，高于 0.50 的本轮筛查值，暂不据此预测前进增量。可保留实际观测用于候选比较。",'',
          '[线性检验记录](results/choices/first_pair.json) · [正负试件形态幅度](results/choices/00_probes.json)']
        if (HERE/'figures/firstpair.png').exists():out+=['','![第一对形态差分](figures/firstpair.png)']
        if (HERE/'animation/firstpair.gif').exists():out+=['','![第一对联合形态扰动](animation/firstpair.gif)']
    proposals=[]
    labels={'corrected':'修正','primary':'仅主梯度','probe':'实测扰动','hold':'未更新'}
    for j in (1,2,3):
        marker=DATA/f'round{j}.json'
        if not marker.exists():continue
        out+=['',f'## 第 {j} 轮','',*headline()]
        for b in BR:
            d=read(DATA/f'{j}{b}_decision.json')
            q=read(DATA/f'{j}{b}_fit.json')
            parent=d['parent']
            n=d['selected']
            assert n==read(marker)['parents'][b]
            des=read(B/'design'/f'{b}{j}.json')
            assert des['source']==n
            arr=load(B/'design'/f'{b}{j}.npz')['a']
            assert [hasharray(k) for k in arr]==des['hashes']==spec(n)['spec']['hashes']
            method='两提案相同' if d['same_as_primary'] and d['role']=='corrected' else labels[d['role']]
            out.append(f"|{b} {parent} → {n}，{method}|"+values(n))
            for row in read(DATA/f'{j}{b}_updates.json'):
                name=row['input']['name']
                x=dict(round=j,branch=b,parent=parent,role=row['input']['role'],case=name,
                       selected=name==n and d['role']==row['input']['role'],physical=physical(name),
                       step_rms_um=row['geometry']['step']['rms_um'],from_start_um=row['geometry']['total']['rms_um'],
                       independent_directions=len(common(q['fit'],b)[1]))
                for i,key in enumerate(KEYS):
                    x['pred_'+key]=row['prediction'][key]-response(parent)[i] if key in row['prediction'] else ''
                    x['actual_'+key]=response(name)[i]-response(parent)[i] if solved(name) else ''
                proposals.append(x)
        out+=['','仅主梯度和实测扰动入选时单列，不能记作修正梯度成功。']
        for b,n in read(marker)['parents'].items():
            v=comparison(n,'LC')
            prev=read(DATA/f'{j}{b}_decision.json')['parent']
            w=comparison(n,prev)
            if b=='A':msg=f"机体推进比上轮变化 {w['pct_body_forward']:+.2f}%，相对初形 {v['pct_body_forward']:+.2f}%，四圈累计 X 为 {v['X']:.3f} mm。"
            elif b=='B':msg=f"机体左移比上轮变化 {summary(n)['late']['left']-summary(prev)['late']['left']:+.3f} mm/圈，机体方向 {v['body_angle']:+.2f}°，世界方向 {v['world_angle']:+.2f}°。"
            else:msg=f"保留初形推进的 {v['pct_progress']:.2f}%，板面摆角比上轮变化 {w['pct_jitter']:+.2f}%，相对初形 {v['pct_jitter']:+.2f}%。"
            out.append(f"\n- {b}　{msg}")
        for row in [v for v in proposals if v['round']==j]:
            idx={'A':'F','B':'L','C':'jitter'}[row['branch']]
            pred,act=row['pred_'+idx],row['actual_'+idx]
            if act=='':continue
            unit='°' if idx=='jitter' else ' mm/圈'
            out.append(f"\n- {row['branch']} {labels[row['role']]} {row['case']} 的目标变化预计 {pred:+.4f}{unit}，实测 {act:+.4f}{unit}，表面 RMS {row['step_rms_um']:.1f} μm。")
        if (HERE/f'figures/round{j}.png').exists():out+=['',f'![第 {j} 轮几何比较](figures/round{j}.png)']
        if (HERE/f'animation/round{j}.gif').exists():out+=['',f'![第 {j} 轮保留构型](animation/round{j}.gif)']
        if j==3 and (HERE/'animation/com_low.gif').is_file():
            out+=['','[第三轮质心分解动图](animation/com_low.gif) · [高清静帧](animation/com_low.png) · [四圈 1 ms 轨迹](results/com_low.csv)']
    if proposals:
        savecsv(B/'predictions.csv',proposals)
        out+=['','[每轮预测与正算差值](results/predictions.csv)']
    last=DATA/'endpoints.json'
    if last.exists() and (stage!='final' or not all(solved(n) for n in read(last)['high'].values())):
        high=read(last)['high']
        out+=['','## 原网格六圈验证','',*headline(),'|HC|'+values('HC')]
        for b,n in high.items():
            if solved(n):out.append(f'|{b} {n}|'+values(n))
        for b,n in high.items():out+=['',b+'　'+endpoint(n,b)]
        if (HERE/'animation/validated.gif').exists():out+=['','![三分支原网格复核](animation/validated.gif)']
    if len(names)>2:out+=['','## 全部新求解','',*headline()]
    for n in names[2:]:
        if solved(n):out.append(f"|[{n}](results/metrics/{n}.json) {' '.join(get(n)['fail'])}|"+values(n))
        else:out+=['',n+' 缺完整轨迹。']
    out+=['','支撑良好并不证明局部无滑动。COMSOL 两种网格的同向变化仅属于数值证据，不能替代实物验证。']
    write(HERE/'STATUS.md','\n'.join(out)+'\n')
def generate(stage):
    names=datafiles()
    if stage.startswith('round') or stage=='final':
        try:subprocess.run([sys.executable,'-B',str(HERE/'geometry21.py')],cwd=HERE,check=True,timeout=400)
        except Exception:traceback.print_exc()
        # Rendering is isolated so errors cannot invalidate completed physical evidence.
        try:subprocess.run([sys.executable,'-B',str(HERE/'replay21.py')],cwd=HERE,check=True,timeout=1550)
        except Exception:traceback.print_exc()
        if stage in ('round3','final'):
            for arg in (['--low','--high'] if stage=='final' else ['--low']):
                try:subprocess.run([sys.executable,'-B',str(HERE/'com21.py'),arg],cwd=HERE,check=True,timeout=400)
                except Exception:traceback.print_exc()
            if stage=='final' and (HERE/'animation/validated.json').is_file():
                try:subprocess.run([sys.executable,'-B',str(HERE/'viewer21.py')],cwd=HERE,check=True,timeout=180)
                except Exception:traceback.print_exc()
    status(stage,names)
if __name__=='__main__':generate(sys.argv[1] if len(sys.argv)>1 else 'progress')
