"""Live Chinese brief assembled only from measured, redacted evidence."""
from benchmark import *
from collections import defaultdict

def maybe(p):return read(p) if p.exists() else {}
def dispatch_time():
    rows=ledger()['items']
    return sum(1 for q in rows if q['state']=='reserved')
def scorecards():
    groups=batches();uu=[];cycles=[]
    for r in records(TRIAL):
        label=r['label'];a=maybe(AUD/(label+'.json'));q=maybe(CHECKS/(label+'.json'))
        u=dict(label=label,group=r['group'],design=r['name'],mode=r['mode'],requested=r['np'],state=r['state'],start=r['start'],
             through_ms=round(1000*r['end']),effective=q.get('ok'),problem=q.get('issue',r.get('issue')),motion=q.get('motion'),
             observed_cores=r.get('trace',{}).get('cores'),cores_equiv=r.get('cpu_avg'),cpu_s=r.get('cpu_s'),rss_peak_MiB=r.get('peak_mib'),
             license_queue=r.get('license_wait_flag'),product_check_s=r.get('product_check_s'),launch_to_probe_upper_s=r.get('checkout_seen'),
             compile_s=r.get('compile_s'),solve_s=r.get('solve_s'),batch_s=r.get('wall_s'),end_to_export_s=r.get('e2e_s'),
             end_to_checked_s=(q['checked_epoch']-r['epoch']) if q else None,
             retimed=r.get('trace',{}).get('retimed'),S6_mm=a.get('S6'),D6_mm_T=a.get('D6'),Dlast2=a.get('Dlast2'),max_cm_error_mm=q.get('cm_max_mm'),
             D6_error=q.get('D6_error'),key=r['key'],mesh=r['mesh'],table=r['table'],code=r['code'])
        uu.append(u)
        if a.get('cycles'):
            for j,(dx,dz,slip) in enumerate(zip(a['cycles'],a['drift'],a['slip'])):
                cycles.append(dict(label=label,design=r['name'],cycle=j+1,from_ms=240+120*j,to_ms=360+120*j,
                     dx_mm=dx,dz_mm=dz,slip_mm=slip,peak_roll_deg=a['per_cycle_roll'][j],backtrack_mm=a['backtrack'][j]))
    table('runs',uu);table('cycles',cycles);table('batches',groups)
    return uu,groups

def comparisons(groups):
    grouped=defaultdict(list)
    for q in groups:
        if q['kind']=='forward':grouped[(q['cores'][0],q['count'])].append(q)
    data=[]
    for (cores,count),items in sorted(grouped.items(),key=lambda p:(p[0][1],p[0][0])):
        good=[x['elapsed'] for x in items if x['ok'] and not stopped(x['branch'])]
        success=sum(q['valid'] for q in items)
        total=sum(q['elapsed'] for q in items)
        data.append(dict(config=f'{cores}×{count}',cores=cores,count=count,n=len(items),qualified=len(good),
              seconds=float(np.median(good or [x['elapsed'] for x in items])),wall=total,success=success,
              rate=success*3600/total,low=min(good or [0]),high=max(good or [0])))
    ranks=[d for d in data if d['qualified']]
    single=next((d for d in ranks if d['config']=='2×1'),None)
    batch=next((d for d in ranks if d['config']=='2×2'),None)
    for d in data:
        d['single_speed']=single['seconds']/d['seconds'] if single and d['count']==1 and d['qualified'] else None
        d['throughput_factor']=d['rate']/batch['rate'] if batch and d['qualified'] else None
    table('speed',data)
    return data

def leaders(values):
    singles=[v for v in values if v['count']==1 and v['qualified']]
    allgood=[v for v in values if v['qualified']]
    def descr(rows,kind):
        if not rows:return '尚无合格实测'
        vals=sorted(rows,key=(lambda x:x['seconds']) if kind==0 else (lambda x:-x['rate']))
        top=vals[0]
        def band(x):
            if kind==0:return x['low'],x['high']
            return min(x['rate'],3600*x['count']/x['high']),max(x['rate'],3600*x['count']/x['low'])
        lo,hi=band(top)
        pool=[x for x in vals if max(band(x)[0],lo)<=min(band(x)[1],hi)]
        shown=[x['config']+('（初测）' if x['qualified']==1 else '') for x in pool]
        return '、'.join(shown)+('，波动范围相交，按并列报告' if len(pool)>1 else '')
    return descr(singles,0),descr(allgood,1)

def brief(rows,groups,m,stage):
    done=[g['group'] for g in groups if g['ok']]
    live=[q['label'] for q in ledger()['items'] if q['state']=='reserved']
    skips=records(OUT/'skipped');events=gates.state()
    stops=stop_text(events)
    end=maybe(OUT/'end.json');plan=maybe(OUT/'plan.json')
    opt=maybe(OUT/'opt_clock.json');host=read(OUT/'host.json')
    links='[操作及口径](README.md) · [启动账本](study/budget.json) · [逐次记录](study/runs.csv)'
    lines=['# MAG-017C ｜ B05 本机测速与六圈推进','',links,'',f"北京时间 {now()[:19].replace('T',' ')}。{'队列已退出，状态 '+end['status'] if end else '进度快照 '+stage}。", '',
           '- 已验收批次 '+('、'.join(done) or '暂无')+'。',
           '- 运行中 '+('、'.join(live) or '当前无已发出的求解')+'。',
           '- 停止或冻结 '+('，'.join(stops) or '无')+'。']
    b=ledger();cost=end.get('elapsed_s',time.time()-b['epoch'] if b['epoch'] else 0)
    lines+=['',f"已启动 **{len(b['items'])}/18**，首发至本次记录 {cost/3600:.2f} 小时。满 8 小时或 18 次即停发。"]
    if stops:
        lines+=['','## 异常分支与未做项','']
        for key,rec0 in events.items():
            if rec0['status'] not in ['STOPPED','FROZEN','RETEST']:continue
            ev=rec0['events'];bad=next((e['affected'] for e in ev if e['status']=='FROZEN'),key)
            last=[x['label'] for x in rows if x['effective'] and x['motion'] and x['design']=='B1' and x['through_ms']==960]
            unperformed={'ALL':'所有依赖任务','F2':'其余基准和更新','OPT':'候选与对照','JOINT':'新形状配旧角度的对照','CONTROL':'改形及转角的实测拆分'}.get(key,'该配置的后续测试')
            lines+=[f"- {key} 涉及 {bad}。已使用 {rec0['used']} 次修正。最后可信 B1 为 {last[-1] if last else '仅上轮离线记录'}。未做{unperformed}。[事件记录](study/branches.json)"]
        if (OUT/'reversal.json').exists():lines+=['','[反向结果的梯度与接触复核](study/reversal.json)']
    if skips:
        lines+=['','未测项按派发时的余量记录。']+[f"- {v['group']}　{v['why']}。" for v in skips]
    optok=any(x['mode']=='adjoint' and x['effective'] for x in rows)
    fwok=any(x['mode']=='forward' and x['effective'] for x in rows)
    proven=max([g['count'] for g in groups if g['ok'] and g['checks']['ok']]+[0])
    lines+=['','## 机器与许可','',
        f"{host['cpu']}，{host['physical']} 物理核、{host['logical']} 逻辑线程，可用 {host['available_cores']} 核。Windows CPU Set 报告单一效率等级。安装 {host['installed_gib']:.0f} GiB，首测前可用 {host['free_gib']:.2f} GiB，工作盘兼临时盘余 {host['disk_work_gib']:.2f} GiB，系统盘余 {host['disk_system_gib']:.2f} GiB，CPU 背景负载 {host['cpu_pct']:.1f}%。[资源记录](study/host.json)","",
        f"COMSOL 6.1.0.252。正算{'已验证' if fwok else '待验收'}，原生伴随{'已验证' if optok else '待验收'}，同机合格实测最高 {proven} 路。{'Optimization Module 查询通过。' if any(r.get('opt_available') for r in records(TRIAL)) else 'Optimization Module 等待本轮完整记录。'}本机许可类型及学校授权能否用于第三方云主机均为未知。[许可依据与适用范围](README.md#许可核查)"]
    lines+=['','## 实测速度与吞吐','']
    if m:
        fastest_name,most=leaders(m)
        lines +=[f"已验收配置中，单次最快为 **{fastest_name}**，吞吐最高为 **{most}**。",'',
           '| 核 × 路 | 合格批 / 总批 | 整批中位分钟 | 相对 2×1 | 有效次/小时 | 相对 2×2 |',
           '|---|---:|---:|---:|---:|---:|']
        def fmt(x):return '—' if x is None else f'{x:.2f}×'
        for d in m:lines.append(f"| {d['config']} | {d['qualified']} / {d['n']} | {d['seconds']/60:.2f} | {fmt(d['single_speed'])} | {d['rate']:.3f} | {fmt(d['throughput_factor'])} |")
        lines+=['','![本机测速](figures/speed.png)','',
            '单次只在同一目标下比时。吞吐合计编译、同步、许可等待、失败、导出与验收的整批墙钟。单批为初测。合格批的时间范围重叠时按并列处理。每次实际 CPU 等效核、峰值内存和独立求解用时见逐次记录。[整批记录](study/batches.csv)']
        usable=[d for d in m if d['qualified']]
        if usable:
            fwd=[v for v in rows if v['effective'] and v['mode']=='forward' and v['design']=='B1']
            fraction=sum(x['solve_s'] for x in fwd)/sum(x['end_to_checked_s'] for x in fwd)
            tmin=min([d['seconds'] for d in usable if d['count']==1] or [0])/60
            vmax=max(d['rate'] for d in usable)
            lines+=['',f"正算求解段占逐任务总时长的 {fraction:.1%}。当前云机对测至少要在同一 B1 和验收口径下单次短于 {tmin:.2f} 分钟，或批量高于 {vmax:.3f} 个有效解/小时。授权未确认，暂不建议短租。"]
    else:lines+=['等待首个合格正算。当前没有可报告的加速比。']
    if plan:lines+=['',f"更新采用每路 {plan['selected']} 核，2T 与 8T 两端{'并发' if plan['parallel'] else '串行'}。按合格单路中位耗时选取，端点是否并行还要核对同核数实测开销与内存。"]
    adj=[g for g in groups if g['kind']=='adjoint']
    if adj:
        lines+=['','### 伴随实测','', '| 组 | 终点 | 每路核 | 整批分钟 | 合格路 |','|---|---|---|---:|---:|']
        for q in adj:lines.append(f"| {q['group']} | "+' / '.join(str(round(rec(i)['end']/.12))+'T' for i in q['labels'])+f" | {q['cores']} | {q['elapsed']/60:.2f} | {q['valid']} |")
    if opt.get('adjoint_s'):lines+=['',f"更新用双端伴随实测总墙钟 {opt['adjoint_s']/60:.2f} 分钟。"]
    if opt.get('round_s'):
        dur=opt['round_s']
        lines+=['',f"**单轮实测 {dur/60:.2f} 分钟**，从原生伴随开始至独立正算验收。按本次线性估算，10 轮需 {10*dur/3600:.2f} 小时，8 小时可完成 {int(28800/dur)} 轮。若另受 18 次启动上限约束，三次启动一轮时最多 6 轮。当前只做一轮，未派发第二轮。"]
    else:lines+=['','尚无完整更新用时，10 轮与 8 小时容量暂不外推。']
    return lines

def update_section(rows):
    lines=['','## 六圈实测与更新','',
        '原 B1 离线复算得到 S₆ 15.913771 mm，首圈 −0.663530 mm，末两圈均值 3.166253 mm/周期。旧解仅用于复核。前两圈不加正向门槛，末四圈另查持续性。[离线结果](study/offline.json)']
    if (OUT/'cycles.csv').exists():
        lines+=['','[全部逐圈侧漂和推进](study/cycles.csv)。以下每格为 X 净推进 / Z 侧漂，单位 mm。','',
             '| 解 | 第 1 圈 | 第 2 圈 | 第 3 圈 | 第 4 圈 | 第 5 圈 | 第 6 圈 | S₆ | D₆ | 末两圈均值 |',
             '|---|---|---|---|---|---|---|---:|---:|---:|']
        for r in rows:
            if not r['effective'] or r['through_ms']!=960 or (r['design']=='B1' and r['group'] not in ('F2','F2X','ADJ','ADJX','A8','A8X')):continue
            a=audit(r['label'])
            lines.append(f"| {r['label']} | "+' | '.join(f'{x:+.4f} / {z:+.4f}' for x,z in zip(a['cycles'],a['drift']))+
                         f" | {a['S6']:.6f} | {a['D6']:.6f} | {a['Dlast2']:.6f} |")
    if (OUT/'no_ascent.json').exists():lines+=['','五项均未通过方向可靠性筛查，保留 B1，未验证。']
    if pred_path('B2').exists() and not stopped('OPT'):
        p=pred('B2');h=read(HIST/'B1.json')
        lines+=['',f"两端前 2T 最大质心坐标差 {max(h['max_cm_mm']):.3g} mm。两芯角梯度为 {h['rad_gradient'][0]:+.6g}、{h['rad_gradient'][1]:+.6g} mm/(周期·rad)。",'',
          '形状按 mm RMS 计，角度按度计，单位方向收益和最终预测均按 mm/周期计。生长与收缩体积、中心及峰值见[封存提案](study/prediction/B2.json)。','',
          '| 部件 | 方向 | 单位收益 | 系数 | 计划 | 修复前 | 修复后 | 分项预测 |','|---|---|---:|---:|---:|---:|---:|---:|']
        for x in p['allocation']:
            lines.append(f"| {x['part']} | {x['direction']} | {x['c']:.7g} | {x['a']:.5f} | {x['plan']:+.6g} | {x['pre']:+.6g} | {x['repaired']:+.6g} | {x['predicted']:+.7g} |")
        lines+=['',f"Δ = {p['delta']:.2f}，r = {p['r']:.6f}，修复后 P = {p['P']:.7f} mm/周期。材料表形态预测 {p['table_mm']:.7f}，形态场差预测 {p['shape_mm']:.7f}。重复误差 {p['e_repeat']:.3g}，映射误差 {p['e_map']:.3g}，ε = {p['eps']:.7f} mm/周期。"]
        if not p['validate']:lines+=['','修复后预测未超过分辨门槛，保留 B1，未发出候选正算。']
        if result_path('B2').exists():
            d=read(result_path('B2'))
            detail=dict(accepted='可行，改善超过分辨门槛且比值达标',low_ratio='实测与预测比值过低',unresolved='改善未超过误差',infeasible='运动或风险未过关',reversal='实测显著反向，已停查')[d['reason']]
            nxt=d['next_delta'] if d['next_delta'] is not None else '停止，不推荐新半径'
            lines+=['',f"**{'接受 B2' if d['accepted'] else '保留 B1'}**。{detail}。联合实测 A = {d['A']:+.7f} mm/周期，六圈合计变化 {6*d['A']:+.6f} mm，ρ = {d['rho']:.5f}。下轮半径建议为 {nxt}。本次未启动下一轮。[验收与风险](study/decisions/B2.json)"]
            if (OUT/'control.json').exists():
                ctrl=read(OUT/'control.json')
                lines+=['',f"依次比较 B1、新形状配 B1 旧角度、联合方案，S₆ 为 "+' → '.join(f"{v:.6f}" for v in ctrl['S6'])+
                          f" mm。改形贡献 {ctrl['shape']:+.6f}，新形状上转角贡献 {ctrl['angle_at_new_shape']:+.6f} mm/周期，后者包含交互作用。[对照](study/control.json)"]
            else:lines+=['','未取得合格的旧角度对照。五项均为预测，只能按联合实测评价整体步长。']
    for picture in ['B1_B2','B1']:
        if (ROOT/'figures'/(picture+'.png')).exists():
            lines+=['',f'![等比例制造构型与参考充磁角](figures/{picture}.png)'];break
    return lines

def render(stage='snapshot'):
    rows,groups=scorecards()
    m=comparisons(groups)
    if groups:
        from views import design_figure,compare_figure
        compare_figure([d for d in m if d['qualified']]);design_figure()
    lines=brief(rows,groups,m,stage)+update_section(rows)
    write(ROOT/'REPORT.md','\n'.join(lines)+'\n')
if __name__=='__main__':render()
