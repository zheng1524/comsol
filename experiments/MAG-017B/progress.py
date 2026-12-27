"""Rebuild light summaries from sealed records. No dispatch in this module."""
from update import *
import csv
def verify_inputs():
    b=ledger();jobs=b['items']
    assert len(jobs)<=40 and len(set(j['label'] for j in jobs))==len(jobs)
    assert sum(j['state']=='reserved' for j in jobs)<=2
    for j in jobs:
        assert 0<=j['epoch']-b['epoch']<=72000
    for tag,run in P['seeds'].items():
        name=tag+'0';s=read(OUT/'seeds.json')[tag];d,a,r=restore(name)
        assert s['row']['run_id']==run and s['initial_id']==r['input_id']
        g=mesh(name);theta=np.deg2rad(d['angles'])
        np.testing.assert_allclose(g['M'],105000*np.column_stack([np.cos(theta),np.sin(theta)]))
        for path,checksum in s['files'].items():
            assert filehash(ROOT.parent/'MAG-017A'/'preserved'/path)==checksum
        if tag in 'BNR':
            for c in read(OUT/'static'/(tag+'_transpose.json')):
                assert c['error']<1.e-5*max(1,abs(c['pullback']))
    assert abs(S['mu']['ABS']-.52)<1e-10 and S['T_ms']==120 and S['B_rms_squared_mT2']==562.5
def base_audit(tag):
    primary=tag+'0'+('a8' if tag in 'BNR' else 'v')
    for lab in (primary+'x',primary):
        if (AUD/(lab+'.json')).exists():
            row=audit(lab)
            if not rec(lab)['trace']['retimed']:return row
def load_rows():
    return [read(p) for p in sorted(AUD.glob('*.json')) if read(p)['frames']==321]
def fmt(x,n=4):
    return '—' if x is None else f'{x:.{n}f}'
def listing(v,n=3):return ' / '.join(fmt(x,n) for x in v)
def report(state,blocked):
    b=ledger();jobs=b['items']
    rows=[];gains=[];motion=[];quarters=[];frontier=[]
    for j in jobs:
        label=j['label']
        q=dict(j)
        if (TRIAL/(label+'.json')).exists():
            r=rec(label);q.update(end_ms=1000*r['end'],mode=r['mode'],key=r['key'],grid_reductions=len(r.get('trace',{}).get('retimed',[])))
        if (AUD/(label+'.json')).exists():
            a=audit(label)
            q.update(checks_ok=a['ok'],failed=a['failed'],D=a['values'][0] if 'values' in a else '')
        rows.append(q)
    table('progress',rows)
    keys=['name','label','ok','valid','failed','signal_D_mm','cycles','drift','phases','peak_side','net_side','backtrack','slip',
          'roll_deg','weak_frames','unloaded','mean_support','balanced_support','minimum_shell_y','J_min','J_max','min_material','max_material','cm_error_mm']
    for a in load_rows():
        r={k:a[k] for k in keys}
        for k,u in a['phase_gaps'].items():
            for col in ('rms_mm','peak_mm','pcb_deg'):r[k+'_'+col]=u[col]
        motion.append(r)
        for j,phase in enumerate(a['quarters_mm']):
            quarters.append(dict(label=a['label'],name=a['name'],cycle=j+5,dx=a['cycles'][j],dz=a['drift'][j],
                q1=phase[0],q2=phase[1],q3=phase[2],q4=phase[3],slip=a['slip'][j],roll=a['per_cycle_roll'][j],support=a['sampled_support_by_cycle'][j]))
    table('motion',motion);table('cycles',quarters)
    base={k:base_audit(k) for k in P['seeds']}
    seq={k:route(k)[2] for k in 'BNR'}
    for tag in 'BNR':
        for r in seq[tag]:
            p=pred(r['name']);parts=p['parts']
            gains.append(dict(**r,angle1=p['angles'][0],angle2=p['angles'][1],delta_deg=p['delta_deg'],
                g_shell=p['terms_mm'][0],g_core1=p['terms_mm'][1],g_core2=p['terms_mm'][2],
                g_angle1=p['terms_mm'][3],g_angle2=p['terms_mm'][4],rms_mm=[k['rms'] for k in parts],peak_mm=[k['peak'] for k in parts],
                gain_mm3=[k['added_mm3'] for k in parts],loss_mm3=[k['lost_mm3'] for k in parts],
                centers_added=[k['grow_center'] for k in parts],centers_removed=[k['shrink_center'] for k in parts]))
    table('rounds',gains)
    for count in range(1+max(len(v) for v in seq.values())):
        v=dict(attempts=count)
        for k in 'BNR':
            a=base[k];qualified=[];accepted=[]
            if a and len(seq[k])>=count:
                if a['ok']:qualified.append((a['signal_D_mm'],a['name']));accepted=qualified.copy()
                for row in seq[k][:count]:
                    if not row['numerical'] and audit(row['validation'])['ok']:qualified.append((row['D_trial'],row['name']))
                    if row['accepted']:accepted.append((row['D_trial'],row['name']))
            v[k],v[k+'_design']=max(qualified,default=(None,None))
            v[k+'_accepted'],v[k+'_accepted_design']=max(accepted,default=(None,None))
        v['B_minus_N']=v['B']-v['N'] if v['B'] is not None and v['N'] is not None else None
        v['accepted_gap']=v['B_accepted']-v['N_accepted'] if v['B_accepted'] is not None and v['N_accepted'] is not None else None
        frontier.append(v)
    table('matched',frontier)
    screened={q['run_id']:q for q in csv.DictReader((ROOT.parent/'MAG-017A'/'study'/'results.csv').open(encoding='utf-8-sig'))}
    compare=[]
    for k,a in base.items():
        if not a:continue
        old=screened[P['seeds'][k]]
        compare.append(dict(run_id=old['run_id'],input_id=old['input_id'],screen_D=float(old['D']),screen_degrees=json.loads(old['phases_mm']),
              screen_Z=float(old['peak_Z_mm']),comsol_D=a['signal_D_mm'],comsol_degrees=a['phases'],comsol_Z=a['peak_side'],ok=a['ok']))
    table('screening_reference',compare)
    stages=dict(monitoring='前台跟踪',running='计算中',first='首轮核查点',two='两轮核查点',paired='跟踪组与 R 轮转',complete='已完成',
                budget='已到预算上限',partial='部分完成',paused='已暂停')
    lines=['# MAG-017B 计算简报','',f"更新于 {now()}。{stages.get(state,state)}，已启动 {len(jobs)} / 40 次，"
           f"已结束 {sum(j['state']!='reserved' for j in jobs)} 次。首发时间 {b['start']}，20 小时停发。"]
    active=[q['label'] for q in jobs if q['state']=='reserved']
    if active:lines+=['','当时正在求解 '+'、'.join(active)+'。实时状态以本地 status.ps1 为准。']
    if blocked:lines+=['','暂停的案例为 '+'、'.join(blocked)+'。见 study/blocked。']
    lines+=['','## 本轮基线与单次对照','','D、四段推进和同相位均方根差用 mm 计。侧倾用度，漂移取 4T 以来的峰值。未通过的 D 只供诊断。','',
            '| run_id | 状态 | D | 四个 90° 区间 | 侧倾 | 漂移 | 1T / 2T 姿态差 |','|---|---|---:|---|---:|---:|---|']
    for k,a in base.items():
        name=P['seeds'][k]
        if not a:lines+=[f'| {name} | 暂无完整记录 | — | — | — | — | — |'];continue
        s='合格' if a['ok'] else ', '.join(a['failed'])
        gaps=[a['phase_gaps'][t]['rms_mm'] for t in ('1T','2T')]
        lines+=[f"| {name} | {s} | {fmt(a['signal_D_mm'])} | {listing(a['phases'])} | {fmt(a['roll_deg'],2)} | {fmt(a['peak_side'],3)} | {listing(gaps)} |"]
    lines+=['','## 等尝试数比较','','各列取截至该尝试数的最高合格观测值。星号表示最高观测值未被接纳为新亲本。未达到同一轮数的格子留空。','',
            '| 尝试 | B05 | N17004 | R2 | B − N | 已接纳构型的差距 |','|---:|---:|---:|---:|---:|---:|']
    for v in frontier:
        def best(tag):return fmt(v[tag])+(' ★' if v[tag]!=v[tag+'_accepted'] else '')
        lines+=[f"| {v['attempts']} | {best('B')} | {best('N')} | {best('R')} | {fmt(v['B_minus_N'])} | {fmt(v['accepted_gap'])} |"]
    lines+=['','## 联合提案','','预测值均为一阶分项。体积表示三张面分别实际新增的体积，各自有等量收缩。恢复阶段不计速度收益。','',
            '| 亲本 → 提案 | 两角增量 ° | 外壳 / 双芯新增 mm³ | 形状预测 | 角度预测 | 实测 D | 实测差 | 判定 |',
            '|---|---|---|---:|---:|---:|---:|---|']
    reasons=dict(resolved_gain='接受',first_stable='首次恢复合格',numerical='数值异常',failed_motion='运动不合格',
                 worse_near_boundary='临界风险增加',unresolved='未分辨',decreased='推进下降')
    for r in gains:
        p=pred(r['name']);s=reasons[r['reason']]
        if r['issues']:s+=' · '+','.join(r['issues'])
        lines+=[f"| {r['parent']} → {r['name']} | {listing(r['delta_deg'],2)} | {listing(r['gain_mm3'],2)} | {fmt(p['shape_mm'])} | {fmt(p['angle_mm'])} | {fmt(r['D_trial'])} | {fmt(r['raw_difference'])} | {s} |"]
    for tag in 'BN':
        if not seq[tag]:continue
        lines+=['',f"### {P['seeds'][tag]}",'']
        lines+=[f'[同尺度构型图](figures/{tag}_history.png) · [推进与风险](figures/{tag}_risk.png) · [同相位回放](figures/{tag}_replay.mp4)','']
        for row in seq[tag]:
            p=pred(row['name']);a=audit(row['baseline']);r=row['name']
            if row['numerical']:lines+=[f"- {r} 数值异常，不能计入改进。"];continue
            v=audit(row['validation']);f0=a['phases'];f1=v['phases']
            lines+=[f"- {r} 相对 {row['parent']}，前半周期合计从 {sum(f0[:2]):+.3f} 到 {sum(f1[:2]):+.3f} mm，"
                    f"末 90° 从 {f0[-1]:+.3f} 到 {f1[-1]:+.3f} mm，峰值横漂从 {a['peak_side']:.3f} 到 {v['peak_side']:.3f} mm。"
                    f"同相位 1T / 2T 差为 {v['phase_gaps']['1T']['rms_mm']:.3f} / {v['phase_gaps']['2T']['rms_mm']:.3f} mm。"
                    f"下一亲本为 {row['next_parent']}。"]
    if (OUT/'diagnostic/N_grid_difference.json').exists():
        labels=['N0a4','N0a4y']
        diag=[read(OUT/'diagnostic'/(k+'_grid.json')) for k in labels]
        lines+=['','## N17004 的 4T 数值诊断','',
            '两种指定步长均在约 390 ms 回退。中间一次 N0a4x 因求解器属性不可用在积分前终止，已计入启动。两次完整导出均保留为诊断，排除出提案构造和 8T 排名。','',
            '| 指定步长 ms | 终步 ms | 最低 J | 材料区最低 J | 3T 至 4T 四段推进 mm | 角度链最大差 mm/rad |',
            '|---:|---:|---:|---:|---|---:|']
        for d in diag:
            lines+=[f"| {d['dt_ms']:g} | {d['solver_ended_ms']:g} | {d['min_J']:.4f} | {d['min_dense_J']:.4f} | {listing(d['transient_3T_4T'])} | {d['probe_max_error']:.2e} |"]
        lines+=['','表中推进发生在计分窗口之前。4T 伴随要求全域 J 大于 0.15 且小于 4，所有实质材料积分点还需介于 0.5 和 1.6。'
                '时间缩步和局部低 J 不在同一时刻，不能直接判为同一原因。未得到合格 8T 基线，无法判断计分期回退和横漂改善或 B05 与 N17004 的差距。','',
                '[初形](figures/N_history.png) · [诊断曲线](figures/N_diagnostic.png) · [2T–4T 同相位回放](figures/N_diagnostic.mp4)']
    lines+=['','## 形状与角度的配对验证','']
    if (OUT/'shape_only.json').exists():
        c=read(OUT/'shape_only.json')
        lines+=[f"{c['parent']} 的 D 为 {fmt(c['D_parent'])}，新形状沿用旧角度时为 {fmt(c['D_shape'])}，联合提案 {c['joint']} 为 {fmt(c['D_joint'])}。"
                f"沿这条路径，形状变化对应 {c['shape_change']:+.4f}，在新形状上换角对应 {c['angle_on_new_shape']:+.4f} mm/周期。"
                +('三项均合格，差值仍需与分辨阈值比较。' if c['qualified'] else '含未通过项，只供诊断。')]
    else:lines+=['尚无新形状配旧角度的合格对照，不能把形状和角度预测当作实测贡献。']
    if base['B'] and base['C']:lines+=['',f"B05 同形两种磁向的观测差为 {base['B']['signal_D_mm']-base['C']['signal_D_mm']:+.4f} mm/周期。"]
    if base['D']:lines+=['',f"B03 计分四周期依次为 {listing(base['D']['cycles'])} mm。"]
    lines+=['','## 复核入口','','见 [启动清单](study/progress.csv)、[轨迹指标](study/motion.csv)、[分周期与相位](study/cycles.csv) 和 [运行方法](README.md)。',
            '离地仅检查相邻 3 ms 样本。更短的事件和连续时长未知。自研初筛仅作参考，不计入本轮成绩。']
    write(ROOT/'REPORT.md','\n'.join(lines)+'\n')

def status():
    b=ledger();print(now(),len(b['items']),'/ 40 launches,',round(remain()),'s before cutoff')
    if (LOC/'owner.json').exists():
        owner=read(LOC/'owner.json');print('owner',owner,'live',bool('exit' not in owner and alive(owner['pid'])))
    for j in b['items']:
        k=j['label'];state=j['state']
        if state=='reserved':
            t=summary(raw(k));file=WORK/k/'pid.json'
            print(k,read(file) if file.exists() else 'preparing','forward',t['last'],'backward',t['backward_last'],'grid reductions',len(t['retimed']))
        else:print(k,state,round(j['seconds']),'s')
    for k in 'BNR':
        parent,_,seq=route(k)
        print(k,len(seq),'/ 4, parent',parent,[(v['name'],v['reason'],v['D_trial']) for v in seq])
    for p in sorted((OUT/'blocked').glob('*.json')):print('blocked',p.name,str(read(p))[:300])
    print('D free %.2f GB'%(shutil.disk_usage(LOC).free/1e9))
if __name__=='__main__':status()
