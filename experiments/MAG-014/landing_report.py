"""Rebuild the paired audit, including the failed 1 ms attempt and the two new solutions."""
from landing_gate import *
def add_retry(add,paired,r):
    mask=read(HERE/'model.json')
    g=read(HERE/'gate.json')
    refs=[x for x in g['summaries'] if x['id'] in ('mx019','mx019A')]
    add('### 落地故障与数值复核')
    add('019 的首次整程尝试在 49.6259766 ms 报负数对数，尚未启场。复现短算把终点设在 49.625 ms，重建得到第 68 号六面体的最小行列式约 −0.036。该单元平均材料占比约 1.52×10⁻⁶，一个角点只连这一个单元。严格零材料分支没有解决问题。原始日志只给出失败时间和表达式，单元定位来自独立短算。')
    add(f"保留原材料、网格、磁场、刚件、接触律和 1 ms 名义步长。只在两件共同的 {mask['active']} 个低占比单元增加数值稳定项，抑制非仿射模式及单元内对数体积变化的波动。未裁剪行列式。90 ms 短算按 3 ms 输出重建，两件的最小行列式分别为 {refs[0]['min_J']:.4f}、{refs[1]['min_J']:.4f}。")
    add('![落地行列式与承载](figures/impact.png)')
    add('[落地诊断与复算](LANDING.md) · [原错误摘录](study/comsol/landing/original_error.json) · [短算汇总](study/comsol/landing/shorts.csv) · [配对判定](study/comsol/decision.json)')
    import csv
    with (HERE/'solver_steps.csv').open(encoding='utf-8') as f:
        summary=list(csv.DictReader(f))
    streams=summary[-2:]
    if all(z['completed']=='True' and z['consecutive']=='True' for z in streams):
        lines=[]
        for tag,z in zip(['019','019 A'],streams):
            lines.append(f"{tag} 共 {z['last_step']} 步，缩步 {z['reduced_lines']} 步，最小步长 {z['min_logged_dt_ms']} ms，累计 {z['nl_failures']} 次非线性失败")
        add('。'.join(lines)+'。两件均完成至 960 ms。1 ms 是名义步长。各次缩步的时刻和步长见[求解日志汇总](study/comsol/landing/solver_steps.csv)。')
    else:
        add('[全部试算的原生步程记录](study/comsol/landing/solver_steps.csv)')
    if (HERE/'reduced_steps.csv').exists() and (ROOT/'figures/stability.png').exists():
        add('![整程步长与支撑](figures/stability.png)')
        with (HERE/'reduced_steps.csv').open(encoding='utf8') as f:
            reduced=list(csv.DictReader(f))
        for tag in [SRC,A]:
            group=[q for q in reduced if q['case']==tag]
            if not group:continue
            js=[float(q['min_J']) for q in group]
            sup=[float(q['support']) for q in group]
            add(f"{tag} 在缩步时刻最近的 3 ms 输出帧中，全域最小 J 的最低值为 {min(js):.4f}，支撑力相对体重在 {min(sup):.3f}–{max(sup):.3f} 之间。")
        add('[逐次缩步与邻近输出](study/comsol/landing/reduced_steps.csv) 记录时间偏差。同一帧可能与多次缩步相邻。输出帧无法重建未收敛的牛顿迭代，不能据此断定缩步原因。')
    if not r['valid']:
        add('整程复核未得到两件都通过检查的配对。未验收的数据仅用于排查。')
        reasons={'positive':'J 非正','bulk':'主体 J 超界','dilation':'刚件积分体积漂移','at_rest':'初始位移非零','contact':'未记录有效落地','support':'计分窗支撑比超界','frames':'输出帧不全'}
        for tag in [SRC,A]:
            name='recheck_'+tag+'.json'
            result=read(PAIR/name) if (PAIR/name).exists() else read(HERE/name)
            if result.get('valid'):continue
            if result.get('checks'):
                fails=[reasons.get(k,k) for k,v in result['checks']['tests'].items() if not v]
                add(f"{tag} 未通过的检查为 {'、'.join(fails)}。最小 J 为 {result['checks']['min_J']:.4f}，计分窗平均承载比为 {result['support']:.4f}，刚件体积最大相对漂移为 {max(result['dilation']):.3%}。")
            else:
                add(f"[{tag} 的原生记录](study/comsol/landing/{name}) 保存了求解状态。")
        return
    rows=[p for p in paired if p['solver']=='COMSOL']
    assert len(rows)==2 and all(y['accepted'] for y in rows)
    a,b=rows
    np.testing.assert_allclose(b['D']-a['D'],r['delta'],atol=1.e-10)
    status='方向和幅度均获初步支持。' if r['supported'] else ('方向一致，幅度超出预设支持范围。' if r['same_direction'] else '未重现正向增益。')
    add(f"**COMSOL 配对增益 {r['delta']:+.5f} mm/周期**，为自研增量的 {r['ratio']:.1%}。{status}幅度判据为自研增量的 50% 至 150%。")
    diff=[b['P'+str(i)]-a['P'+str(i)] for i in range(1,5)]
    add('四个时段的配对位移变化分别为 '+'、'.join(f'{v:+.4f}' for v in diff)+f" mm。计分窗内的支撑切换次数从 {a['switch_count']} 到 {b['switch_count']}，自研两件均为 16。")
    bycycle=np.subtract(b['cycles'],a['cycles'])
    np.testing.assert_allclose(bycycle.mean(),r['delta'],atol=1.e-10)
    i=int(np.argmax(np.abs(diff)))
    add('从第 5 到第 8 周期，019 A 相对 019 的净位移差依次为 '+'、'.join(f'{v:+.4f}' for v in bycycle)+f' mm。四个相位中变化最大的是 {30*i}–{30*(i+1)} ms，差值为 {diff[i]:+.4f} mm。')
    add(f"自研在 60–90 ms 从回退变为前进。COMSOL 同一时段由 {a['P3']:+.4f} 变为 {b['P3']:+.4f} mm。两件承载低于体重 10% 的样本数分别为 {a['below_10_pct']}/160 和 {b['below_10_pct']}/160。切换次数反映支撑分布，不能单独说明推进效率。")
    for tag in [SRC,A]:
        y=read(PAIR/('recheck_'+tag+'.json'));c=y['checks']
        add(f"{tag} 在 321 个输出时刻的全域行列式范围为 {c['min_J']:.4f}–{c['max_J']:.4f}，刚件相体积最大相对变化 {max(y['dilation']):.3%}。")
    audit_rows=read(HERE/'vertex_audit.json')
    if all(y['verified_frames']==321 for y in audit_rows):
        err=max(y['absolute_error'] for y in audit_rows)
        early=max(y['prefix_cm_error_mm'] for y in audit_rows)
        add(f"两件整程与各自 90 ms 短算的前 31 帧质心差最大为 {early:.3g} mm。")
        add(f"另按 1370 个节点及各相质量重算 321 帧质心，用微米量化轨迹所得 D 与直接积分所得 D 的最大绝对差为 {err:.7f} mm/周期。[节点复算](study/comsol/landing/vertex_audit.json)")
    add('同一设置各完成一次。余下 1 个完整算例名额不足以对两件共同加密。判定仅对应当前离散模型，不能替代收敛检查或实物验证。')
def deliver():
    from report import report
    from audit_pair import check,shape_audit
    from impact_plot import draw
    from step_trace import traces
    table('comsol/landing/solver_steps',traces())
    checks=check()
    put(HERE/'vertex_audit.json',checks)
    table('comsol/landing/local_motion',shape_audit())
    draw()
    from stability_plot import draw_stability
    draw_stability()
    report(True,refresh=False)
if __name__=='__main__':deliver()
