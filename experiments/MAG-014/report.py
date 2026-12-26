"""Write the Chinese checkpoint or final review using measured results only."""
from evidence import *
def yes(x):return '通过' if x else '未过'
def md(keys,lines):
    h='| '+' | '.join(keys)+' |'
    return '\n'.join([h,'|'+'---|'*len(keys)]+['| '+' | '.join(map(str,l))+' |' for l in lines])
def fmt(x,n=4):return '—' if x is None else f'{x:.{n}f}'
def report(final=False,refresh=True):
    b,trial,motion,geo,paired,native=process(final and refresh)
    tags={r['id']:r for r in trial};mov={r['id']:r for r in motion}
    a=read(TEST/'D_decision.json');b1=read(TEST/'B1_decision.json')
    den=optional(OUT/'resolution.json');b2=optional(TEST/'B2_decision.json')
    gate=read(C/'score.json');src=read(C/'source.json')
    loc=transfer_checks();readback=read(NEXT/'verified.json')
    n0=optional(PAIR/'decision.json');errors=optional(OUT/'events.json').get('exceptions',[])
    title='后台收尾，存在未验证项' if final and (errors or not any(v.get('valid') for v in n0.values() if isinstance(v,dict))) else ('条件队列已收尾' if final else '阶段结果，实验运行中')
    text=[]
    def add(s):text.append(s.strip())
    add(f"""# MAG-014 V2　从载荷时序到单变量改形

**{title}**　{now()}　|　[任务书](TASK_MAG_014.md) · [复算与恢复](RUN.md) · [方法及边界条件](METHOD.md)

| 问题 | 本轮证据 |
|---|---|
| 能否发现可复算特征并组合 | 能。只用 019 的一条推进梯度监督 7 个数据驱动的时间模式。早晚方向余弦 {src['repeat']:.5f}，在源件上覆盖 {src['E']:.1%}。 |
| 单个标量改形能否带来真实净推进 | 019 A 上 M2 增加 **{tags['D_M2']['gain']:.4f} mm/周期**，保留完整身体梯度增益的 **{a['ratio']:.1%}**。横漂与弱承载加重。 |
| 能否自动迁移并超过旧方向 | **未证实**。019 A 上组合覆盖率低于旧方向。037 只有 6.43%，且遗漏远端加料区。两件同根，均有历史观察。 |
| 修正能否兼顾风险 | 首轮三表面修正保留了正推进，并降低横漂和弱承载。两项仍越软线。未修正件更快，代价是风险上升。 |

本轮从 [MAG-013 固定提交](https://github.com/zheng1524/comsol/tree/{PROTOCOL['base']}/experiments/MAG-013) 的实际隐式场静止起步。ABS 单地面 μ=0.52，周期 120 ms。表中 D 为全质量质心 4–8T 的平均纵向净位移，单位 mm/周期。所有结果来自仿真，未经实物验证。""")
    if 'recheck' in n0:
        a1=n0['recheck']
        if a1['valid']:
            msg='方向和幅度均落在预定范围内' if a1['supported'] else ('方向一致，幅度未达预设判据' if a1['same_direction'] else '没有重现正向提升')
            add(f"**COMSOL 补查**　两件均完成 8T。配对增益 {a1['delta']:+.5f} mm/周期，自研为 {a1['reference']:+.5f} mm/周期，{msg}。[落地故障与复算记录](LANDING.md)")
        else:add('**COMSOL 补查**　短算通过，整程未取得有效配对。详见 [复算记录](LANDING.md)。')
    if not final:add('前台完成首轮 B、D 首对、COMSOL 双件静态导入与 019 短程试算。后续按门槛运行，结束时重新生成此页并发布。')
    add('## C　从原始记录到一个动作')
    add("""019 在 X=30.875 mm 处有 8 帧超过当地半峰值，34.0625 mm 处仅 4 帧。相邻位置的峰形与持续时间不同。于是选用全体节点的法向载荷做观察，保留周期内的时间顺序，不设热点、相位段或迎地面筛选。

![发现过程](figures/discovery.png)

每个模式是用 019 前两计分周期求出的时间曲线。每个节点的 40 点平均载荷与曲线作内积，得到该模式在节点的有符号响应。每列在拉回后的面积坐标按源件范数归一化，用一次岭回归确定符号和相对权重。下表单列余弦和删项得分均在早段计算，删项只置零，保留其他系数。""")
    add(md(['模式','主峰 ms','信号能量','源尺度','系数','单项 c','单项 E','删后 E','早晚 c'],
        [[r['mode'],r['peak_frame']*3,f"{r['energy']:.2%}",fmt(r['norm'],2),fmt(r['coefficient'],5),fmt(r['single_c'],3),f"{r['single_c']**2:.2%}",f"{r['without_E']:.2%}",fmt(r['repeat'],4)] for r in src['ablation']]))
    ex=read(C/'chain.json')['example']
    add(f"""模式 1 的信号能量占 50.7%，单用只覆盖 0.89%。模式 3 单用最强，约 49.1%。完整早段组合提升 {(src['early_fit']**2-src['strongest_E'])*100:.1f} 个百分点。删掉模式 3 降至 45.1%，删掉模式 5 几乎无变化。没有根据目标重选模式。

**一个位置的计算过程。** 019 的 X={ex['reference_x']:.3f} mm 截面在第 48 ms 附近达 {max(ex['time_signal']):.2f} mN。模式 1、2、3 的响应依次为 81.65、55.16、46.94，按尺度与系数加权后分别贡献 −0.0220、+0.0358、+0.0565，七项合计 {sum(ex['weighted_response']):+.4f}。节点权重三线性映射到材料场，再经过外壳占据体积导数和体积切空间投影，纵向加料导数峰在 70.5 mm。标量导数的几何中心差分与伴随内积均为 0.18654736。单步冻结观测，下一件重新提取。这里只定义局部坐标。

[原始站位](study/stations.csv) · [完整曲线与算例](study/discovery/chain.json) · [模式表](study/features.csv) · [封存时间和摘要](study/discovery/sealed.json) · [拟合前判据](study/discovery/criterion.json)""")
    add('## 跨构型定位　037 漏掉了哪里')
    add('![定位与覆盖率](figures/transfer.png)')
    add(md(['亲本','方法','有符号 c','覆盖率 E','方向导数','加料峰 mm','减料峰 mm'],
        [[r['parent'].replace('3163_',''),r['method'],fmt(r['cos']),f"{r['E']:.2%}",fmt(r['slope'],5),r['x_add'],r['x_remove']] for r in gate['rows']]))
    add("""M0 是旧方向重投影，M1 是 3 mm 高斯平滑的旧空间场，M2 是封存的 C-Auto，M3 是当地完整身体梯度。分母均为该亲本全部可动身体坐标的梯度平方范数。四个周期共享一条标签，只计一个源件样本。目标历史已有公开观察，程序先封存两件的带符号预测再独立评分，属于回顾性检验。

019、019 A、037 中，七模式解释平均载荷矩阵平方范数的 99.2%、91.5%、79.9%。三者的加权节点截面最大值都在 X=72.31 mm。037 的真实加料导数峰却在 81.5 mm，邻近 81.875 mm 的组合权重仍为负。事后把 X≥75 mm 的体积导数相加，M2 为 −1.05，M3 为 +3.25，方向相反。可检验的假设是，同一时刻的载荷在不同形体上可能承担不同的支撑或滑移作用。当前数据只支持定位失配，不能确立机制。

019 A 达 0.50，释放 D。037 低于 0.30，且比更好的基线低 1.06 个百分点，未达到高出 10 点的要求。E1、E2 均停。源件检验通过，未启用 C-8。对全新构型仍需一次亲本正算才能获得动态输入，尚无全局省算力结论。

[评分](study/screen.csv) · [站位响应](study/reactions.csv) · [能量](study/localization.csv) · [分区诊断](study/regions.csv)""")
    add('## B 与 D　实际边界和验收')
    add('![实际边界](figures/boundaries.png)')
    add(md(['试件','父 D','一阶增益¹','实测 D','实测增益','RMS / 峰值 μm','硬验收','导出用途'],
      [[r['id'],fmt(r['base']),fmt(r['repaired_linear']),fmt(r.get('D')),fmt(r.get('gain')),f"{r['rms']*1e3:.2f} / {r['peak']*1e3:.2f}",yes(r['hard']) if r['hard'] else '、'.join(r['issues']),{'risk_step':'修正件','combination':'组合件','body_control':'身体对照','':'仅比较'}.get(r['selected'])] for r in trial]))
    add('¹ 一阶值对修复后的材料差求内积。B 合并三表面，D 只计外壳，两组各自在组内等幅。新父件须通过硬验收且增益严格超过 0.003。')
    add(md(['构型','侧倾 ×10⁵ rad²','横漂 mm²','弱载 ×10⁴','净侧移 mm','低于 10% / 1% 帧','峰值侧倾 °','失载 ms'],
        [[k,fmt(r['outputs'][1]*1.e5,3),fmt(r['outputs'][2]),fmt(r['outputs'][3]*1.e4,3),fmt(r['total_side'],3),f"{r['below10']} / {r['below1']}",fmt(max(r['roll_peak']),2),fmt(r['flight_ms'],2)] for k in mov for r in [result(k)]]))
    add('风险干预线依次为 0.00030462 rad²、0.055 mm²、0.00010。弱载衡量低于体重 10% 的缺口平方均值。失载列是计分窗内最长连续腾空时长，低于 1% 的离散帧单列。')
    add('### B　减去风险分量之后')
    for j,r in [('B1',b1),('B2',b2)]:
        if not r:
            add('第二轮待执行。' if not final else '第二轮未取得完整判定，见运行记录。');continue
        valid='、'.join(r['fd']['verified'])
        add(f"**{j}**　核准 {valid}，四项最大相对误差 {max(r['fd']['relative']):.4%}。推进与侧倾、横漂、弱载的梯度余弦依次为 "+'、'.join(fmt(q,4) for q in r['cosines'][0][1:])+'。')
        for key in [j+'_projected',j+'_half']:
            if key not in tags:continue
            v=tags[key];act='、'.join(v['active']) or '无'
            add(f"{key} 的活动约束为 {act}，修正范数占原向量 {v['correction']:.2%}，夹角 {v['control_angle_deg']:.2f}°。预测与实测增益为 {fmt(v['prediction'])} 和 {fmt(v.get('gain'))}。")
            if v.get('D'):
                p=read(PLAN/(key+'.json'))
                delta=np.array(result(key)['outputs'])-p['baseline']
                add('三项风险预测变化与实测变化依次为 '+ '、'.join(f"{i:+.4g} / {j:+.4g}" for i,j in zip(p['prediction'][1:],delta[1:]))+'。')
        add('继续条件通过，选用 '+r['selected']+'。' if r['selected'] else '本轮停止，原因 '+r['stop']+'。')
    add("""第一轮受峰值限制，三表面 RMS 共同缩至约 9.1 μm。未修正时外壳最大外扩在 X=71 mm，芯 2 向芯 1 调配 8.46 mm³。投影后最大外扩移至 X=25.5 mm，X=36 mm 附近内收，磁材调配减为 2.17 mm³。对应横漂下降 7.7%、弱载下降 5.8%，但侧倾略升。相对等幅未修正件少获得 0.9362 mm/周期。风险方向几乎抵消了推进方向。

首轮的主要额外位移出现在 30–90 ms，四周期内低于 1% 体重的记录由未修正件的 4 帧减到 0 帧。轨迹侧移随时间仍在积累。""")
    if b2 and b2.get('selected'):
        l=b2['selected'];r=result(l);v=np.array(r['outputs'])-result(b1['selected'])['outputs']
        add(f"第二轮从实际修正件重新求四个梯度，连续两轮通过硬验收。总增益 {r['outputs'][0]-result(A)['outputs'][0]:+.4f} mm/周期。第二轮横漂变化 {v[2]:+.5g}、弱载变化 {v[3]:+.5g}。"+('至少一项风险有累积。' if max(v[2:])>0 else '两项风险均未增加。')+'仍越线的软指标为 '+('、'.join(r['guard_crossed']) or '无')+'。')
    add('![修正轨迹](figures/risk.png)\n\n![修正动画](figures/risk.gif)')
    add('### D　用一个正标量改外壳')
    add("""外壳 RMS 相差 0.045%，两个芯哈希不变。M2 的 α=0.94426，方向导数 0.55044，线性预测 +0.51975，按修复后材料差为 +0.52015。标量变化由预测的 0.22336 到实际的 0.22165。原始与修复后有符号表面位移余弦 0.9941。

M2 在 X=63.0、Y=2.5、Z=9.64 mm 附近外扩 55.6 μm，在 X=32.0 mm 附近内收 49.4 μm。M3 的最大外扩集中在 X=71.0 mm 中线，显著内收在 X≈90.2 mm 侧缘。三维局部峰和纵向积分峰意义不同。M2 四段位移较父件分别增加 0.079、0.174、0.170、0.163 mm，主要来自 30–120 ms。第一次支撑切换从约 36 ms 延后到 39 ms，四周期总切换次数仍为 16。横向净移由 0.537 升到 0.729 mm。""")
    if 'D_M0' in tags:
        r=tags['D_M0']
        if 'D' in r:
            add(f"等幅实测时，组合相对 M0 的推进差为 {tags['D_M2']['D']-r['D']:+.5f} mm/周期，M0 硬验收{yes(r['hard'])}。"+('组合在此父件上超过旧方向。' if tags['D_M2']['D']-r['D']>.003 and r['hard'] else '本次没有形成超过合格旧方向的明确优势。'))
    if 'D_perp' in tags:
        r=tags['D_perp'];add(f"正交残差的修复后组合变化相对同长最大线性变化为 {r['q_relative']:+.2%}，实测增益 {fmt(r.get('gain'))} mm/周期。"+('保持组合近似不变仍有合格增益，表明组合遗漏了有用方向。' if r['accepted'] else '未获得合格的独立增益。'))
    for k in ['M0','perp']:
        if (PLAN/('D_'+k+'_skipped.json')).exists():add('D_'+k+' 修复后未满足等幅或近似正交要求，未开正算。')
    if den:
        add(f"控制场一次加密至 3 mm。身体维数 {den['base']['count']} → {den['fine']['count']}，M2 覆盖率 {den['base']['E']:.2%} → {den['fine']['E']:.2%}，残差范数 {den['base']['residual_norm']:.4f} → {den['fine']['residual_norm']:.4f}。组合、完整梯度、残差的物理体积场新旧余弦分别为 "+'、'.join(fmt(c) for c in den['field_cos'])+'。复用了原材料场导数，未重拟合。')
    elif not final:add('增益保留超过 70%，释放等幅旧方向、符合条件的正交反例和一次基底加密。')
    add('![外壳对照](figures/body.png)\n\n![外壳动画](figures/body.gif)')
    add('动画使用相同时间轴和坐标比例，显示 4–8T 中剖面 1× 位移，6 ms 一帧。刚件按三维姿态投影，体表由运动节点插值。')
    add('## A　COMSOL 独立配对')
    add("""019 → 019 A 的真实三表面 RMS 为 0.021939 mm，外壳与两芯的局部峰为 0.12955、0.12086、0.17858 mm。直接在力学网格传递隐式值会把两芯峰压到 0.03591、0.04000 mm。改为原始 0.5 mm 场先取相，再压缩为子单元积分表。两件共用 961 个六面体与 1370 个顶点，9 列数值逐项回读一致。质量与自研离散质量吻合，惯量张量相对差 2.05% 和 2.06%，初始硬间隙 2.8662 和 2.8432 mm。表内两芯体积增量 +20.76、−21.02 mm³，硬边界为 +20.56、−20.56 mm³。保留微小体积再分配，不保证局部硬峰在积分压缩后完全保真。

自研配对增益为 +0.86144 mm/周期，第三时段由 −0.150 变为 +0.238 mm。下表按 30 ms 四等分列出每周期平均净位移。按 X<50 mm 的支撑份额过半记切换，支撑小于体重 1% 的样本略去。""")
    add(md(['求解器','名义步长 ms','构型','验收','D','0–30','30–60','60–90','90–120','切换次数','平均承载比'],
          [[r['solver'],r['dt_ms'],r['id'],yes(r['accepted']),fmt(r['D'])]+[fmt(r['P'+str(i)],3) for i in range(1,5)]+[r['switch_count'],fmt(r['mean_support'],3)] for r in paired]))
    if not final:add('两件导入与 019 的 18 ms 短程试算通过。完整配对待执行，尚无跨模型支持结论。')
    if 'recheck' in n0:
        from landing_report import add_retry
        add_retry(add,paired,n0['recheck'])
    for k in ['standard','half']:
        if k=='standard' and 'recheck' in n0:continue
        if k not in n0:continue
        u=n0[k];name='1 ms' if k=='standard' else '0.5 ms'
        if u.get('valid'):
            line=f"{name} 配对 ΔD={u['delta']:+.5f} mm/周期，为自研增量的 {u['ratio']:.1%}。"
            line+=('方向与幅度在预定范围内。' if u['supported'] else '方向相同，幅度未获支持。' if u['same_direction'] else '没有重现正向提升。')
            q=[r for r in paired if r['dt_ms']==(1. if k=='standard' else .5)]
            shift=[q[1]['P'+str(i)]-q[0]['P'+str(i)] for i in range(1,5)]
            line+='四段配对差分别为 '+'、'.join(f'{v:+.3f}' for v in shift)+' mm。'
            line+='切换总次数从 '+str(q[0]['switch_count'])+' 到 '+str(q[1]['switch_count'])+'，自研两件均为 16。'
            add(line)
        else:add(name+' 未获得有效完整配对，保持未验证。详见 [原生运行记录](study/native.csv)。')
    if 'increment_drift' in n0:add(f"两件同时步长减半，增量漂移为 {n0['increment_drift']:+.5f} mm/周期。有限对账不能说明全面收敛。")
    if final and not n0:add('完整配对未验证，见原生日志和异常清单。')
    add("""未扩展 019 B。独立弱式采用高模量近似表示两刚件，接触采用积分牵引，和自研显式刚件、黏结及接触冲量存在差异。未调参追平。

![配对核查](figures/pair.png)

[几何与惯量](study/geometry_pair.csv) · [求解器记录](study/native.csv) · [相位及切换时刻](study/pair.csv)""")
    add('## 核验、开销与可重启文件')
    add(f"本次已计 **{b['F']:g}F / 19，{b['R']:g}R / 10，{b['COMSOL']:g} / 4 个完整 COMSOL 名额**。同父全精度重放缓存复用，0F。静态双导入和一次 18 ms 短程试算单列。无新增 E 成本。")
    if 'recheck' in n0:
        t=read(PAIR/'landing/gate.json')
        add(f"此次补查另做 {t['short_count']} 个不超过 90 ms 的短程试验，含提前停止的诊断。原始整程失败保留 1 个名额，两件复核按尝试分别记账。")
    add(md(['类别','F','R','完整 COMSOL','记录的任务秒数之和'],[[g]+[f"{sum(q['charged'] for q in b['items'] if q['group']==g and q['kind']==k):g}" for k in ['F','R','COMSOL']]+[round(sum(q.get('seconds',0) for q in b['items'] if q['group']==g),1)] for g in ['B','D','A']]))
    if errors:add('运行异常见 [队列事件](study/events.json)。'+'、'.join(e['step'] for e in errors))
    for row in native:
        if row['state']!='done' and not (row['id']=='standard_3163_019' and 'recheck' in n0):add(row['id']+' 未完成，状态 '+row['state']+'。')
    add('独立进程按三场原始字节重建的合格件有 '+ '、'.join(readback['cases'])+'。B 原方向只作实测对照。D 各件独立起于 019 A，不接到 B 后代。')
    add("""[试件总表](study/trials.csv) · [风险预测与实测](study/prediction.csv) · [差分](study/finite_difference.csv) · [部位贡献](study/parts.csv) · [三维峰值](study/boundaries.csv) · [逐周期及相位](study/motion.csv) · [成本](study/cost.csv) · [可重启件](next_start/selection.json) · [失败及修复](METHOD.md#失败及修复)""")
    write(ROOT/'README.md','\n\n'.join(text)+'\n')
    log('report',title)
if __name__=='__main__':report('final' in sys.argv[1:])
