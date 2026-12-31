"""Build evidence tables and Markdown from solved COMSOL jobs only. No physics dispatch."""
from base18 import *
from pathlib import Path
def history():
    geom=rows(AE/'study/geometry.csv')
    trials=rows(AE/'study/decisions.csv')
    data=[]
    for name in ['G_P_007','G_P_008','H_P_001','H_P_002']:
        x=next(d for d in trials if d['name']==name)
        parts=[d for d in geom if d['name']==name]
        assert len(parts)==3
        rms=1000*np.array([float(d['rms']) for d in parts])
        data.append(dict(name=name,trust_radius=float(x['actual_radius']),rms_um=np.mean(rms**2)**.5,
              shell_um=rms[0],core1_um=rms[1],core2_um=rms[2],peak_um=1000*max(float(d['peak']) for d in parts),
              angle1_deg=json.loads(x['angle_changes_deg'])[0],angle2_deg=json.loads(x['angle_changes_deg'])[1],
              deltaS6_um=1000*float(x['delta_S6_mm']),deltaD_um=1000*float(x['delta_D_mm']),net6=float(x['S6_mm'])))
    savecsv(OUT/'legacy_radius.csv',data)
    return data
def fmt(x,d=4):
    if x is None:return '—'
    return f'{x:+.{d}f}'
def main(stage):
    def obj(p):return read(OUT/p)
    # Older live controllers may only recognize quarter-millisecond retries.
    # Re-read closed logs only. This never starts a solver or changes a design.
    if (BASE/'axis18.json').is_file():
        from audit18_fine import refresh
        refresh()
    legacy=history()
    from evidence18 import history_graph,screen_figure
    history_graph(legacy)
    allrows={f.stem:read(f) for f in sorted((OUT/'metrics').glob('*.json'))}
    plans={p.stem:read(p) for p in (OUT/'plans').glob('*.json')}
    lock=obj('lock.json') if (OUT/'lock.json').exists() else None
    result=[]
    for name,r in allrows.items():
        x=r.get('score',{});y=r.get('early',{});a=r['rig']
        if r.get('solved'):assert sha(OUT/'traces'/(name+'.csv'))==r['trace_sha']
        result.append(dict(name=name,root=r['root'],level=r['level'],role=plans.get(name,{}).get('role','field'),
         h=a['h'],source_x=a['x'],source_z=a['z'],T=a['T'],start=a['boot'],seconds=r['timing']['duration_s'],
         steps=r['observed_steps'],strict_dt=r.get('strict_internal_steps'),substeps=r.get('recovery',{}).get('substeps',0),solved=r['solved'],fail=' '.join(r['fail']),old_warnings=' '.join(r.get('old_warnings',[])),
         **{k:x.get(k,'') for k in ['X','Z','bx','bz','effZ','absZ','nZ','net','body_angle','world_angle','angle_error','heading_max','yaw_delta','n_positive','mode']},
         **{k:r.get(k,'') for k in ['yaw','roll','peak','minN','weak_ms','flight_ms','bottom','dense_min','dense_max','balance']},
         early_x=y.get('bx',''),early_z=y.get('bz',''),cycles=json.dumps(x.get('cycles',[]))))
    if result:savecsv(OUT/'scores.csv',result)
    doc=['# MAG-018　运动选择性形态优化','',
      '[新坐标图解与动画](ZUP.md)采用 +X 向前、+Y 向左、+Z 向上。下文原始求解器坐标为 X 向前、Y 向上、Z 向右。','',
      '[磁场、原网格和信赖域复核](CHECKPOINT.md) · [历史成果三幅图](FIGURES.md) · [方法及复算](RUN.md) · [方案](protocol.json) · [原生输入清单](results/native/)','',
      '## 已完成的工作','',
      '本轮新实验只用 COMSOL 6.1。低精度 L 为 16 × 6 × 5 网格、两周期预加载和两周期驱动。高精度 H 为 32 × 6 × 8 网格、两周期预加载和六周期驱动。名义内步与输出间隔均为 1 ms。旧显式仿真器只涉及历史材料与图示。']
    if (BASE/'ZUP_FINAL.md').is_file() and all(n in allrows and allrows[n]['solved'] for n in ('V01','HA','HB')):
        doc[2:2]=['[六周期高精度验证与同步动画](ZUP_FINAL.md)　A 减小了偏航但连续五步回退。B 每步净位移均超过 1 mm，同时右转 75.57°，未实现稳定横行。下文原网格的方向夹角按第 3 至 6 步计算。','']
    if result:
        ct=[sum(q['solved'] and q['level']==s for q in result) for s in 'LH']
        doc+=['',f'已复核的原生输出包括 {ct[0]} 次短程与 {ct[1]} 次全程，另有 {len(result)-sum(ct)} 次没有完整可信输出。[逐案汇总](results/scores.csv) · [逐时刻数据](results/traces/) · [姿态与质量核对](results/metrics/)']
    isaxis=(BASE/'axis18.json').is_file() and read(BASE/'axis18.json')['mode']=='centerline'
    if isaxis:
        from axis_report18 import report as axis_report
        doc+=axis_report(allrows,stage)
    isheight=not isaxis and (BASE/'distance18.json').exists() and read(BASE/'distance18.json').get('mode')=='working_height'
    if isheight:
        from height_report18 import report_height
        doc+=report_height(allrows)
    if (BASE/'CHECKPOINT.md').exists() and 'H11' in allrows and 'H14' in allrows:
        doc+=['','### 共同初形筛选进展','',
          '首批 18 个工况中，11 个通过物理筛选，但都向后退。有平均前进的 6 个都超过 9 倍自重的冲击线。两次原网格复核 H14 与 H11 也超线。L08 与 L09 通过改变球心偏置得到 148.2° 的机体方向差。这两组的形态完全相同。',
          '','[逐周期高低精度对照](CHECKPOINT.md) · [偏置对照动画](animation/offset_pair.mp4) · [30 次几何检查](results/geometry_calibration.csv)']
        if isheight:
            doc+=['','以下为原形态分支的筛选记录。原有前进候选的验证和形态更新已暂停。当前首先检查任意方向的步长及其对空间偏差的敏感性。']
        elif isaxis:
            doc+=['','[此前侧偏试验的逐案结果](results/working_height.md)和[偏置对照](figures/13_height_neighbors.png)只作历史参考。W05 与 W06 在低电量中断后已被中线方案取代，未产生有效轨迹。']
        elif not lock:
            if (OUT/'refine_rank.json').exists() and not obj('refine_rank.json')['ordered']:
                doc+=['','补测后仍没有合格且持续前进的初形，筛选在原预算内结束。双分支均未启动，也未验证端点。']
            else:
                doc+=['','原筛选于 05:53 因没有合格共同初形中止。补测从 78 mm、120 ms 的 L14 出发，保持频率与水平位置，首先测试 80 和 81 mm。本文档尚未记录冻结初形或任何梯度更新。']
        if 'L18' in allrows and 'L19' in allrows:
            for key in ['L18','L19','L20','L21']:
                r=allrows.get(key,{})
                if not r.get('solved'):continue
                u=r['score']
                doc+=['',f"{key} 在 {r['rig']['h']} mm、球心 Z {r['rig']['z']:+d} mm 下，机体 X / Z 为 {u['bx']:+.5f} / {u['bz']:+.5f} mm/周期，峰值 {r['peak']:.2f} 倍自重。两个周期的 X 分别为 {u['cycles'][0][2]:+.5f} 和 {u['cycles'][1][2]:+.5f} mm。"]
    retimed=[n for n,m in allrows.items() if m.get('solved') and m.get('recovery')]
    if retimed:doc+=['','**有内步缩短的完整输出**　'+ '、'.join(retimed)+'。对这些算例只按实际输出的 1 ms 时间戳计分，标注为探索性证据。涉及这些算例的微小增量需用相同内步再核实。']
    if not isaxis and not isheight and stage!='final' and not (stage=='review' and (OUT/'refine_rank.json').exists() and not obj('refine_rank.json')['ordered']):
        doc+=['','**阶段记录。** 双分支最终判断尚未完成。更新只纳入已经复核的输出。']
    doc+=['','## 已有证据能否支持扩大信赖域','',
      '从 017E 的同向尺度试验回读真实表面变化。表中三表面 RMS 是三块各自均方根位移平方平均后再开方。增量相对各自亲本 G0 或 H0。','',
      '| 试件 | 实际信赖域长度 | 三表面 RMS μm | 局部峰值 μm | 两芯角度变化 ° | 步长增量 μm/周期 | 六周期净位移 mm |',
      '|---|---:|---:|---:|---:|---:|---:|']
    for a in legacy:doc.append('| {name} | {trust_radius:.3f} | {rms_um:.3f} | {peak_um:.2f} | {angle1_deg:+.3f} / {angle2_deg:+.3f} | {deltaD_um:+.4f} | {net6:+.4f} |'.format(**a))
    for i in (0,2):
        a,b=legacy[i:i+2]
        doc+=['',f"{a['name'][0]} 组信赖域长度为原来的 {b['trust_radius']/a['trust_radius']:.2f} 倍，实际 RMS 为 {b['rms_um']/a['rms_um']:.2f} 倍，净步长增量为 {b['deltaD_um']/a['deltaD_um']:.2f} 倍。"]
    doc+=['','两组都伴随角度变化且最终仍在后退。G 组的小范围响应近似线性，H 组的参数长度和身体形变已经明显脱钩。依据这两组不能把步长增量归因于纯改形。[历史尺度表](results/legacy_radius.csv) · [原台账](../MAG-017E-two-chains/CHAINS.md)']
    doc+=['','![已归档的形变尺度和净步长](figures/05_radius.png)']
    if result:
        doc+=['','## 球磁体、初形及原网格验证','',
        '球心为 (x, −h, z) mm。所有带符号的位移为每周期平均值，单位 mm。L 用前两驱动周期，H 用末四驱动周期，H 的前两周期另见汇总。偏航是计分窗口内相对初始纵轴的最大绝对值。峰值用驱动段的总法向载荷除以自重。','',
        '| 试件 | 身体 | h / x / z | 周期 ms | 世界 X / Z | 机体 X / Z | 偏航 ° | 峰值 | 横向净行程比 | 状态 |',
        '|---|---|---|---:|---:|---:|---:|---:|---:|---|']
        for r in result:
            if r['role'] not in ('field','parent','endpoint'):continue
            tag=f"[{r['name']}](results/metrics/{r['name']}.json)"
            left=f"| {tag} | {r['root']} | {r['h']} / {r['source_x']} / {r['source_z']} | {r['T']} |"
            if not r['solved']:
                doc.append(left+' — | — | — | — | — | '+r['fail']+' |');continue
            desc={'reverse':'后退','forward':'前进','diagonal':'斜向','lateral':'横向候选','stalled':'近停滞','oscillation':'往复','turning':'转向','inconsistent':'方向不一致'}.get(r['mode'],r['fail'])
            doc.append(left+' {X:+.4f} / {Z:+.4f} | {bx:+.4f} / {bz:+.4f} | {heading_max:.2f} | {peak:.2f} | {effZ:.3f} | '.format(**r)+desc+' |')
        doc+=screen_figure(allrows)
        old=allrows.get('L00',{})
        if old.get('solved'):
            s=old['score']
            doc+=['',f"95 mm 原位置的实算短程对照为机体 X {s['bx']:+.5f}、Z {s['bz']:+.5f} mm/周期。该时间窗不与旧的六周期末段直接相减。"]
            group=[m for n in ['L02','L01','L05','L06','L07'] if (m:=allrows.get(n,{})).get('solved')]
            for m in group:
                a=m['rig'];x=m['score']
                assert m['root']==old['root'] and dict(a,h=0)==dict(old['rig'],h=0)
                assert read(OUT/'native'/(m['name']+'.json'))['mesh_sha']==read(OUT/'native/L00.json')['mesh_sha']
                label='通过单案运动筛选' if not m['fail'] else '剔除，未通过 '+', '.join(m['fail'])
                doc+=['',f"仅将 h 从 95 改至 {a['h']} mm，机体 X 变化 {x['bx']-s['bx']:+.4f}、Z 变化 {x['bz']-s['bz']:+.4f} mm/周期。{label}。"]
            doc+=['','这组对照固定了形态、网格和频率，可识别当前模型内改变磁铁位置的总效应。磁场强度和空间梯度共同变化，不能把总效应单独归因于其中一项。']
        if (BASE/'animation/field_heights.json').exists():
            doc+=['','[三种高度同步俯视动画](animation/field_heights.mp4) · [动画数据与尺度](animation/field_heights.json)']
        if (BASE/'animation/field_pair.json').exists():
            doc+=['','[75 与 65 mm 同步俯视动画](animation/field_pair.mp4) · [动画数据与尺度](animation/field_pair.json)']
    if lock:
        doc+=['',f"锁定 [共同起点](results/lock.json) {lock['base']} 与高精度对照 {lock['ref']}，横向目标为 "+('+Z' if lock['sign']==1 else '−Z')+'。按优先级检查同向推进、低偏航、连续周期横向净运动和机械约束。']
        sample=allrows[lock['base']]
        x=sample['score']
        doc+=['',f"初形短程的机体 X 和 Z 分别为 {x['bx']:+.5f} 与 {x['bz']:+.5f} mm/周期。横向净行程比 {x['effZ']:.1%}，有 {x['nZ']} / {x['periods']} 个周期与净横移同号。峰值为自重的 {sample['peak']:.2f} 倍。"]
        if lock['transfer'].get('fallback') or sample['fail'] or lock['transfer'].get('exploratory'):
            doc+=['','共同初形或跨网格复核有未达项，两条路线作为探索试验单独记录。']
        if not lock['transfer']['both']:doc+=['','**跨网格迁移警告。** 共同起点的全部条件未在两级计算中同时通过。两条分支仅作探索，需看原网格端点。']
        if (OUT/'gradient.json').exists():
            g=obj('gradient.json');cos=g['cos']
            doc+=['',f"机体两梯度的夹角 {g['angle']:.2f}°，余弦 {cos:+.4f}，去掉与另一梯度平行的部分后，保留的范数比例为 {np.sqrt(max(0,1-cos*cos)):.1%}。[数值与正反差分](results/gradient.json)"]
        log=[]
        for branch in 'AB':
            if not (OUT/f'branch_{branch}.json').exists():continue
            state=obj(f'branch_{branch}.json')
            doc+=['','## 分支 '+branch+'　'+('推进并压低横向位移' if branch=='A' else '增强横向净位移并压低纵向位移'),'',
                  f"实际接受 {len(state['accepted'])} 次。步长以机体坐标统计。ρ 是实际综合增量与预测值之比，未预测正综合增量时不计算。",'',
                  '| 试件 | 亲本 | 本步 RMS μm | 相对初形 RMS μm | 机体 X / Z | 运动角 ° | 偏航 ° | ρ | 结论 |',
                  '|---|---|---:|---:|---:|---:|---:|---:|---|']
            for its in state['visits']:
                for v in its:
                    n=v['name'];plan=plans[n];x=allrows[n];score=x.get('score',{})
                    choice='接受' if v['accepted'] else ('单梯度对照' if v['role']=='control' else ('候选' if v['eligible'] else ', '.join(v['reason'])))
                    val=v.get('rho',-999)
                    eta=f'{val:.2f}' if val!=-999 else '—'
                    s=f"| [{n}](results/plans/{n}.json) | {v['parent']} | {v['step_rms']:.2f} | {plan['total_rms']:.2f} |"
                    if score:doc.append(s+' {bx:+.5f} / {bz:+.5f} | {body_angle:+.2f} | {heading_max:.2f} | '.format(**score)+eta+' | '+choice+' |')
                    else:doc.append(s+' — | — | — | — | 未完成 |')
                    log.append(dict(name=n,branch=branch,parent=v['parent'],role=v['role'],factor=v['multiplier'],
                        local_um=v['step_rms'],global_um=plan['total_rms'],peak_um=plan['total_peak'],moved_mm3=plan['moved'],
                        dx=score.get('bx',''),dz=score.get('bz',''),pred_x=v['expected'][0],pred_z=v['expected'][1]*lock['sign'],
                        delta_x=v.get('delta',[''])[0],delta_z=v['delta'][1]*lock['sign'] if 'delta' in v else '',
                        cosine=plan['cos'],rho=eta,accepted=v['accepted'],status=choice))
        if log:
            savecsv(OUT/'updates.csv',log)
            doc+=['','## 改形幅度和机器人步长','',
              '同一方向的半步、整步、加倍步都从共同起点独立生成。比较实际 RMS 和机体目标步长增量，同时要求非目标位移收敛。[全部更新与对照](results/updates.csv)']
            for k in 'AB':
                group=[v for v in log if v['branch']==k and v['parent']==lock['base'] and v['name'][1:3]=='01' and v['role']=='joint' and v['delta_x']!='']
                if not group:continue
                target=lambda q:q['delta_x'] if k=='A' else q['delta_z']*lock['sign']
                text='，'.join(f"{q['local_um']:.2f} μm 对应 {target(q):+.5f} mm/周期" for q in group)
                doc+=['',k+' 分支，'+text+'。']
                good=[v for v in group if v['accepted']]
                if good and len(group)==3:
                    g=good[0]
                    if g['factor']==2 and g['local_um']>1.25*group[1]['local_um']:
                        doc+=['','本方向的大步通过前向验证且综合收益最高，初始半径有扩大空间。更大半径尚未证明。']
                    else:doc+=['','当前最大名义步没有显示可优先采用的优势。检查几何缩步和转向约束后再决定半径。']
                else:doc+=['','本组证据不足以支持直接放宽信赖域。']
            from final18 import sizes
            doc+=sizes(lock,log)
            if isaxis:
                from first_split18 import summarize_split
                doc+=summarize_split(lock,allrows)
        if (OUT/'endpoints.json').exists():
            from final18 import conclude
            try:
                doc+=conclude(lock,allrows,stage)
            except Exception:
                import traceback
                traceback.print_exc()
                doc+=['','三组汇总图未完整生成，请参见[逐案数值](results/scores.csv)和[端点](results/endpoints.json)。']
    if result:
        from bend18 import report
        doc+=report(allrows)
    if stage in ('field','parent','gradients','branch','validation','final','review'):
        from verify18 import checks,files
        checks();files()
    write(BASE/'README.md','\n'.join(doc)+'\n')
if __name__=='__main__':main(sys.argv[1] if len(sys.argv)>1 else 'progress')
