"""One prospective selection file and launch budget before any 017E trial."""
from paths_e import *
from metrics_e import metrics
from screen_batch import LOCAL,CODES,next_case
import shutil
RISK=['tilt','side_exc','impact_peak','impact_rise','loaded_transfer','side_slide','upright','mean_support','flight','prolonged_unloading']
def target(v):
    f=v['active']
    problem=[k for k in f if k in RISK]
    if 'tilt' in problem:return 'tilt'
    if 'upright' in problem:return 'upright'
    keys=problem or f or ['tilt','side_exc','impact_peak','impact_rise']
    return max(keys,key=lambda k:v['raw'][k])
def reserve(v):
    return max(v['raw'][k] for k in RISK)
def prevention_risk(v):
    return max(('tilt','side_exc','impact_peak','impact_rise'),key=lambda k:v['raw'][k])
def worst(v):
    return max(0.,max(v['raw'][k] for k in v['raw']))
def time_of(v,k):
    return v.get(dict(tilt='roll_at',side_exc='side_at',upright='roll_at',impact_peak='peak_ms',
            impact_rise='rise_end_ms',loaded_transfer='transfer_time',flight='min_r_ms',
            prolonged_unloading='worst_weak_ms',side_slide='side_at').get(k,''),'全程')
def priority(v):
    if v['eligible']:return (3,v['S6_mm'],-reserve(v))
    if v['route']=='PERFORMANCE_ONLY':return (2,-worst(v),v['S6_mm'])
    return (1,-worst(v),v['S6_mm'])
def s_priority(v):
    severe=bool({'tilt','upright'}&set(v['failed']))
    other=sum(k in v['failed'] for k in ('impact_peak','impact_rise','loaded_transfer','side','flight'))
    group=4 if severe else (3 if v['route']=='REPAIR_ONLY' else (2 if v['eligible'] else 1))
    return (group,v['S6_mm']>0,other>0,v['roll_deg'] if severe else reserve(v),v['S6_mm'])
def choose(values):
    valid=[v for v in values if v['route']!='HOLD']
    assert valid,'No physical baseline'
    pp=sorted(valid,key=priority,reverse=True)
    ss=sorted(valid,key=s_priority,reverse=True)
    p=pp[0];s=ss[0]
    if s==p and len(valid)>1:
        choices=[v for v in ss[1:] if v['name']!=p['name']]
        if choices:s=choices[0]
    joint=s['route']=='PERFORMANCE_ONLY'
    focus=prevention_risk(s) if joint else target(s)
    mode='prevention' if s['eligible'] else ('repair_with_prevention' if joint else 'repair')
    bottom=max(0.,s['S6_mm']*.90) if s['eligible'] else (s['S6_mm'] if joint else None)
    return dict(P=p['name'],S=s['name'],P_mode='advance' if p['eligible'] else 'repair',S_mode=mode,
                focus=focus,protect_S6_mm=bottom,alternates_P=[v['name'] for v in pp if v!=p],
                alternates_S=[v['name'] for v in ss if v!=s],
                best_qualified=(p['name'] if p['eligible'] else None))
def select():
    assert next_case(LOCAL) is None
    assert not list(JOBS.glob('*/reserved.json')) and not list((S/'plans').glob('*.json'))
    check_core()
    good=[];costs=[];lines=[];taken=0
    for c in CODES:
        w=R/c
        taken+=int((w/'reserved.json').exists())
        if load_json(w/'status.json')['state']!='AUDITED':
            assert (w/'isolated.json').exists();lines.append('|'+c+'|隔离|—|—|—|—|—|');continue
        rec=load_json(SCREEN/'checks'/(c+'.json'))
        costs.append(rec['wall_s'])
        v=metrics(c);good.append(v)
        assert rec['log_sha']==v['log_sha']
        reason='、'.join(v['failed']) or '无越限'
        k=target(v) if v['route']!='HOLD' else 'HOLD'
        lines.append(f"|{c}|{v['route']}|{v['S6_mm']:+.5f}|{v['roll_deg']:.4f} @ {v['roll_at']}|{v['peak_bw']:.4f} @ {v['peak_ms']}|{v['rise_bw']:.4f} @ {v['rise_start_ms']}–{v['rise_end_ms']}|{reason}，{k} @ {time_of(v,k)}|")
    assert taken==7
    ch=choose(good)
    v={k['name']:k for k in good};p=v[ch['P']];s=v[ch['S']]
    d0=now()
    dump(S/'selection.json',dict(sealed=d0,values=good,**ch),True)
    desc=['# 子代实算前的选择记录','',f'选择时间 {d0}。此时更新正算启动数为零。S₆ 以 mm 计，侧倾以度计，时间为绝对 ms，载荷与增载以自重为单位。@ 后标注相应时刻。','',
        '|编号|资格|S₆|侧倾|载荷峰值|快速增载|未通过项与重点窗口|','|---|---|---:|---:|---:|---:|---|',*lines,'',
        '## 推进链','',f"主选 {ch['P']}，原始 S₆ 为 {p['S6_mm']:+.5f} mm。备选依次为 "+'、'.join(ch['alternates_P'])+'。',
        '优先取已全面合格的有效前进设计，按净推进选取其中最强的起点，同等推进再比较稳定余量。无合格者先考察恢复资格。初始选择使用同一制造约束及固定晶格。只有合格到合格的实测增益进入推进链统计。','',
        '## 稳定链','',f"主选 {ch['S']}，原始 S₆ 为 {s['S6_mm']:+.5f} mm，侧倾 {s['roll_deg']:.4f}°，重点为 {ch['focus']}。备选依次为 "+'、'.join(ch['alternates_S'])+'。',
        '优先真实侧倾或失去正立的病例，其次考虑其他可解释的失稳，再考虑稳定余量偏小的构型。保持原始全部判据，逐次复查新最坏窗和旧危险窗。']
    if ch['S_mode']=='prevention':
        desc.append(f"该亲本未越线，按预防性改善处理。要求 {ch['focus']} 的原始值与平滑风险都下降，S₆ 不低于 {ch['protect_S6_mm']:.5f} mm（原值的 90%），保持全面合格。")
    elif ch['S_mode']=='repair_with_prevention':
        desc.append(f"稳定项全部通过，{ch['S']} 在可用独立谱系中有较小的安全余量。该构型仅在推进类判据上失格。按推进修复处理，同时预防性降低 {ch['focus']}（原关键时刻 {time_of(s,ch['focus'])} ms）。S₆ 底线为 {ch['protect_S6_mm']:+.6f} mm，每步还要较其亲本改善，原始及平滑风险必须同时下降。要求原始净推进超限严格下降，不得新增失效。仍倒退时仅报告推进缺口及余量变化。")
    else:
        desc.append('优先降低最坏的连续超限，禁止新增或恶化各项失效。允许为修复暂时牺牲推进，全过线再争取恢复。')
    desc+=['','每个候选的实际输入和运行成本由 [初始表](configuration/seeds.csv) 和逐组审计留档。接触和磁芯各自用可变形范围内的 2 mm 平滑方向测量响应，双角单独试探。从实际定容和间距校验后得到的半径决定各块可用自由度。']
    write_text(S/'selection.md','\n'.join(desc)+'\n',True)
    mean=float(np.mean(costs));median=float(np.median(costs))
    # A bounded number of one-solver runs. Reallocate only within the global limit.
    slots=24
    clock_bound=float(np.ceil((1.32*max(mean,median)*slots+3600)/3600))
    start=time.time()
    b=dict(started=now(),start_epoch=start,stop_epoch=start+clock_bound*3600,upper_hours=clock_bound,
        max_launches=slots,cores=8,solver_processes=1,min_remaining_s=round(max(mean,median)),
        screen_wall_s=costs,screen_launched=taken,screen_new=6,screen_recovery=0,
        plan=dict(P_probes=5,S_probes=5,new_design_repeats=2,scale_checks=2,
              P_trials=3,S_trials=3,P_cross=2,S_control=1,contingent=1),
        guards=dict(minimum_D=.003,start_radius=1.,max_radius=2.,min_rho=.1,release=.75,shrink=.4,
            shape_unit_mm=.010,angle_unit_deg=.20,peak_limit_mm=.13,blur_mm=2.,prevent_floor_ratio=.90),
        available_work_gib=shutil.disk_usage(E).free/2**30)
    assert sum(b['plan'].values())==slots
    dump(S/'budget.json',b,True)
    print('Sealed selection',ch,'cap',slots,'maximum hours',clock_bound)
if __name__=='__main__':select()
