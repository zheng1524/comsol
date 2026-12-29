"""Read-only comparison of the seven named cases. Only AUDITED runs enter numerical tables."""
import argparse, csv, json, math
from pathlib import Path
from timing import rig_id, environment, PERIOD_MS

ROOT=Path(__file__).resolve().parent
WORK=['window','core']+[k+'_net_uJ' for k in ['rotate','stretch','gradient','gradient_trapezoid','source','delta_mB']]+[k+'_activity_uJ' for k in ['rotate','stretch','gradient']]+['gradient_trapezoid_abs_diff_uJ','direct_rms_mNm','gradient_rms_mNm']
CYCLE='cycle from_ms to_ms dx_mm dz_mm slip_mm backtrack_mm peak_roll_deg peak_N_mg peak_N_ms mean_N_mg left_sample_mean_N_mg unloaded_samples cop_ref_min_mm cop_ref_max_mm share_low_x_impulse friction_x_impulse_mNs magnetic_x_impulse_mNs magnetic_y_impulse_mNs'.split()
FIELD='preload_dx_mm last_preload_30ms_dx_mm preload_vx_last3ms_mm_s preload_end_N_mg preload_end_Fx_mN preload_end_Fy_mN peak_abs_magnetic_Fy_N'.split()
MOTION='S6_mm last2_mean_mm peak_roll_deg peak_side_mm slip_mm steady_support_mg momentum_support_mg support_residual_mg'.split()
from stability import policy_id
STAB='peak_bw peak_ms rise_bw rise_start_ms rise_end_ms loaded_shift_mm max_abs_dvy_mm_s min_bw longest_weak_ms event_count preload_peak_bw excess_2bw_ms'.split()
CYCLE+='max_rise_bw max_loaded_shift_mm min_support_bw flags'.split()
EVENT='code first_ms last_ms cycle reason peak_bw peak_ms rise_bw rise_start_ms rise_end_ms loaded_shift_mm shift_start_ms shift_end_ms max_abs_dvy_mm_s'.split()
KEYS='route policy_id code run_id state issue newton fixture_id key sha_table status eligible failed pending first_dx_mm'.split()+STAB+FIELD+MOTION+WORK[2:]


def read(p):
    return json.loads(p.read_text(encoding='utf-8-sig'))


def check(ok,msg):
    if not ok:raise ValueError(msg)


def write(p,keys,rows):
    with p.open('w',encoding='utf-8-sig',newline='') as f:
        w=csv.DictWriter(f,fieldnames=keys)
        w.writeheader();w.writerows(rows)


def case(d,code,seed,state):
    m=read(d/'manifest.json');a=read(d/'motion.json');f=read(d/'field_diagnostics.json')
    check(m['newton'] in ('auto','hnlin'),'unknown Newton profile')
    check(m['angles_deg']==seed['angles'],'angle identity')
    check(m['fixture']==environment() and m['canonical'] is True,'fixture or mapping')
    check(f['canonical_table'] is True and len(m['sha_table'])==64,'material table')
    for obj in [m,f]:
        check(obj['design']==code and obj['key']==seed['key'],'design identity')
        check(obj['fixture_id']==rig_id(),'fixture ID')
    for obj in [state,a,f]:
        check(obj.get('newton',m['newton'])==m['newton'],'Newton mismatch')
        check(obj.get('fixture_id',rig_id())==rig_id(),'fixture mismatch')
        check(obj.get('key',seed['key'])==seed['key'],'key mismatch')
    check(a['status'] in ('eligible','not_eligible','incomplete') and
          a['eligible']==(a['status']=='eligible') and
          a['eligible']==(not a['pending'] and not a['failed']),'motion status')
    st=a['stability']
    check(st['policy_id']==policy_id() and a['sampled_ms']==1,'stability rules or sampling')
    check(a['eligible']==(a['route']=='CANDIDATE'),'route')
    check(all(st['passed'][k]==a['checks'][k] for k in st['passed']),'contact audit')
    check(len(st['events'])==st['metrics']['event_count'],'events')
    check(len(a['cycles'])==len(f['cycles_mm'])==6,'cycle count')
    cycles=[]
    for i,c in enumerate(a['cycles']):
        check(c['cycle']==i+1 and c['from_ms']==(2+i)*PERIOD_MS and
              c['to_ms']==(3+i)*PERIOD_MS,'cycle window')
        check(abs(c['dx_mm']-f['cycles_mm'][i])<1e-8,'cycle dx')
        cycles.append(dict(code=code,newton=m['newton'],**{k:c[k] for k in CYCLE}))
    check(abs(a['S6_mm']-sum(f['cycles_mm']))<1e-8 and abs(a['S6_mm']-f['S6_mm'])<1e-8,'S6')
    with (d/'work_by_cycle.csv').open(encoding='utf-8-sig',newline='') as stream:
        work=[dict(code=code,newton=m['newton'],window=r['window'],core=r['core'],
                   **{k:float(r[k]) for k in WORK[2:]}) for r in csv.DictReader(stream)]
    expected={(i,j) for i in ['park','1','2','3','4','5','6','all6'] for j in ['1','2','both']}
    check(len(work)==24 and {(r['window'],r['core']) for r in work}==expected,'work windows')
    all6=next(r for r in work if r['window']=='all6' and r['core']=='both')
    row=dict(newton=m['newton'],fixture_id=m['fixture_id'],key=m['key'],sha_table=m['sha_table'],
             status=a['status'],eligible=a['eligible'],failed=','.join(a['failed']),pending=','.join(a['pending']),
             first_dx_mm=cycles[0]['dx_mm'],**{k:f[k] for k in FIELD},**{k:a[k] for k in MOTION},
             **{k:all6[k] for k in WORK[2:]})
    row.update({k:st['metrics'][k] for k in STAB},route=a['route'],policy_id=st['policy_id'])
    for r in [row,*cycles,*work]:
        check(all(math.isfinite(x) for x in r.values() if isinstance(x,float)),'nonfinite')
    check(read(d/'status.json')==state,'changed status')
    return row,cycles,work


def sweep(a):
    st=a['stability'];d=st['metrics'];tail=st['sensitivity']
    fixed=[key for key,v in a['checks'].items() if not v and key not in
                  ('impact_peak','impact_rise','preload_settled')]
    result=[]
    for peak in (2.5,3.,3.5):
        for rise in (1.5,2.,2.5):
            bad=fixed.copy()
            if d['peak_bw']>peak:bad.append('impact_peak')
            if d['rise_bw']>rise:bad.append('impact_rise')
            if tail['pre_other'] or tail['pre_peak']>peak or tail['pre_rise']>rise:bad.append('preload_settled')
            ref=(peak,rise)==(3.,2.)
            ok=not bad
            if ref:check(ok==a['eligible'],'reference rule mismatch')
            result.append(dict(peak_limit=peak,rise_limit=rise,reference=ref,eligible=ok,
                               changed=(ok!=a['eligible']),unmet=','.join(bad)))
    return result


def report(runs,out):
    roster=read(ROOT/'roster.json')
    check(len(roster)==7,'expected seven designs')
    rows={};cycles=[];work=[];events=[];sens=[]
    for code,seed in roster.items():
        d=runs/code
        row=rows[code]=dict(code=code,run_id=seed['run_id'],state='MISSING')
        if not (d/'status.json').is_file():continue
        try:
            state=read(d/'status.json')
            row['state']=state['state']
            if state['state']!='AUDITED':continue
            data,cy,w=case(d,code,seed,state)
            diag=read(d/'motion.json')
            ev=diag['stability']['events']
            sens.extend(dict(code=code,**v) for v in sweep(diag))
            events.extend(dict(code=code,**v) for v in ev)
            row.update(data);cycles.extend(cy);work.extend(w)
        except (ValueError,TypeError,KeyError,OSError,StopIteration,IndexError,AttributeError) as e:
            row.update(state='REPORT_REJECTED',issue=str(e) if isinstance(e,(KeyError,ValueError)) else type(e).__name__)
    out.mkdir(parents=True,exist_ok=True)
    write(out/'sensitivity.csv','code peak_limit rise_limit reference eligible changed unmet'.split(),sens)
    write(out/'events.csv',EVENT,events)
    write(out/'summary.csv',KEYS,rows.values())
    write(out/'cycles.csv',['code','newton']+CYCLE,cycles)
    write(out/'work.csv',['code','newton']+WORK,work)
    fmt=lambda x:'—' if x is None else f'{x:.4f}'
    md=['# 固定球磁下的六圈观测','',
        '按预登记顺序列出。空值表示未获得可核验数据。负值和零推进均保留。不同牛顿策略分开解释。','',
        '|编号|求解状态|牛顿策略|运动筛查|预载漂移 mm|末 30 ms 漂移 mm|首圈 mm|六圈 mm|末两圈均值 mm|',
        '|---|---|---|---|---:|---:|---:|---:|---:|']
    for code,r in rows.items():
        v=[fmt(r.get(k)) for k in ['preload_dx_mm','last_preload_30ms_dx_mm','first_dx_mm','S6_mm','last2_mean_mm']]
        md.append('|'+ '|'.join([code,r['state'],r.get('newton','—'),r.get('status','—'),*v])+'|')
    md+=['','## 驱动段稳定性','',
        '限值为预注册的仿真筛选假设。BW 为整机自重。仅 CANDIDATE 进入推进比较。REPAIR_ONLY 等待稳定性修复，PERFORMANCE_ONLY 表示只欠推进表现，HOLD 需要先核验。','',
        '|组别|分组|峰值 BW|峰时 ms|6 ms 内最大增载 BW|高载换端最大距离 mm|事件数|未通过项|',
        '|---|---|---:|---:|---:|---:|---:|---|']
    for key,r in rows.items():
        vals=[fmt(r.get(k)) for k in ('peak_bw','peak_ms','rise_bw','loaded_shift_mm','event_count')]
        md.append('|'+ '|'.join([key,r.get('route','—'),*vals,r.get('failed','—')])+'|')
    b,c=rows['B0'],rows['C0']
    md+=['','## B05 同形充磁对照','']
    if (b['state']==c['state']=='AUDITED' and b['newton']==c['newton'] and
        b['sha_table']==c['sha_table'] and roster['B0']['hashes']==roster['C0']['hashes']):
        md.append(f"B0 减 C0 的六圈位移差为 {b['S6_mm']-c['S6_mm']:+.4f} mm，预载位移差为 {b['preload_dx_mm']-c['preload_dx_mm']:+.4f} mm。两者的充磁方案不同。")
        if not (b['eligible'] and c['eligible']):md.append('至少一组未通过完整运动筛查，仅报告观测差值。')
    else:md.append('缺少同材料表、同求解设置且两组均通过数值审计的配对数据，暂不计算差值。')
    md+=['','## 两芯六圈合计','',
         '|编号|直接力矩 RMS|梯度力矩 RMS|转向净功|伸缩净功|梯度净功|梯度功两算法绝对差累计|',
         '|---|---:|---:|---:|---:|---:|---:|']
    for code,r in rows.items():
        md.append('|'+code+'|'+'|'.join(fmt(r.get(k)) for k in ('direct_rms_mNm','gradient_rms_mNm','rotate_net_uJ','stretch_net_uJ','gradient_net_uJ','gradient_trapezoid_abs_diff_uJ'))+'|')
    md+=['','力矩单位 mN·m，功单位 μJ。合力矩可能掩盖两芯反向弯曲，结合 work.csv 分芯结果和 cycles.csv 中的承载与滑移解释。功比不能换算为推进贡献。缺失与失败组不外推，不自动选定优化起点。']
    (out/'REPORT.md').write_text('\n'.join(md)+'\n',encoding='utf-8')
    return rows


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--runs',type=Path,default=ROOT/'local/runs')
    p.add_argument('--out',type=Path,default=ROOT/'local/report')
    args=p.parse_args()
    rows=report(args.runs,args.out)
    print({k:r['state'] for k,r in rows.items()})
