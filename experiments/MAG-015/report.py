"""Deterministic reporting from checks and predictions. This path never launches COMSOL."""
from figures15 import *
from optimize import PLAN,readout,ledger,TRIAL,P,NAMES
def opt(p):return read(p) if p.exists() else {}
def md(headers,rows):
    def line(r):return '| '+' | '.join(str(x).replace('|','／').replace('\n',' ') for x in r)+' |'
    return '\n'.join([line(headers),line(['---']*len(headers)),*[line(r) for r in rows]])
def nums(a,f='.4g'):return '、'.join(format(v,f) for v in a)
def issues(a):return '通过' if not a else '、'.join(a)
def evidence():
    b=ledger();costs=b['items']
    assert len({r['label'] for r in costs})==len(costs)
    table('cost',costs)
    rows=[];cycles=[];credit=[];moves=[];checks=[]
    for e in costs:
        n=e['label'];rec=opt(TRIAL/(n+'.json'));q=opt(AUD/(n+'.json'))
        if not q:continue
        tr=rec['trace']
        checks.append(dict(source='COMSOL',model=S['model'],name=q['name'],label=n,frames=q['frames'],valid=q['valid'],accepted_motion=q['ok'],
            rejected=q['failed'],end_ms=q['through_ms'],min_J=q['J_min'],max_J=q['J_max'],min_dense=q['min_material'],max_dense=q['max_material'],
            rms_shape=q['rms_shape'],peak_shape=q['peak_shape'],dilation=q['dilation'],shell_y=q['minimum_shell_y'],cm_error_mm=q['cm_error_mm'],
            steps=tr['last'][0],nl_fail=tr['last'][3],reductions=len(tr['reductions']),elapsed_s=e.get('seconds')))
        if q['frames']!=321:continue
        assert q['settings']==readout('impact')['settings']
        rows.append(dict(source='COMSOL',model=S['model'],case=q['name'],label=n,**dict(zip(NAMES,q['values'])),valid=q['valid'],
            hard=q['ok'],issues=q['failed'],support=q['mean_support'],peak_roll_deg=q['roll_deg'],peak_side=q['peak_side'],net_side=q['net_side'],
            slip=q['slip'],weak_frames=q['weak_frames'],air_samples=q['unloaded'],sustained=q['persistent'],phases=q['phases'],cycles=q['cycles']))
        for i in range(4):
            cycles.append(dict(source='COMSOL',model=S['model'],case=q['name'],label=n,cycle=i+5,net=q['cycles'][i],backtrack=q['backtrack'][i],
                        roll_deg=q['per_cycle_roll'][i],drift=q['drift'][i],load_weighted_slip=q['slip'][i],weak=q['per_cycle_weak'][i]))
    for j in [1,2]:
        plan=opt(PLAN/f'R{j}_directions.json');pred=opt(PLAN/f'R{j}_prediction.json');dec=opt(PLAN/f'R{j}_decision.json')
        for t in plan.get('rows',[])+pred.get('candidates',[]):
            for item in t['parts']:
                moves.append(dict(round=j,source='geometry',model=S['model'],case=t['name'],parent=plan['parent'],**item,
                            total_rms=t['rms'],global_peak=t['peak'],pose=restore(t['name'])[0],repair=t['repair'],minimum_bridge=t['geometry']['min_gap']))
        if not dec:continue
        for t,q in zip(pred['candidates'],dec['rows']):
            for k,v in enumerate(NAMES):
                vals=t['contributions'][k];assert abs(sum(vals)-t['change'][k])<1e-9
                credit.append(dict(round=j,source='COMSOL_difference',model=S['model'],case=t['name'],metric=v,
                            **dict(zip(pred['axes'],vals)),prediction=t['change'][k],actual=q['actual'][k],residual=q['forecast_residual'][k],
                            noise_D=q['noise'],unexplained_norm=t['unexplained_norm'],issues=q['issues'],accepted=dec['accepted']==q['label']))
    for key,rs in [('checks',checks),('outcomes',rows),('cycles',cycles),('credits',credit),('moves',moves)]:
        table(key,rs)
    return b,rows,checks
def render(phase):
    b,rows,checks=evidence()
    starters=[read(OUT/'screen'/(t+'.json')) for t in read(OUT/'screen/charges.json')['attempts']]
    selection=read(OUT/'selection.json');name=selection['selected']
    d,a,init=restore(name);g=init['geometry'];imp=read(OUT/'imports'/(name+'.json'))
    hit=readout('impact')
    baseline=opt(AUD/'baseline.json');finish=opt(OUT/'end.json');stop=opt(OUT/'stop.json')
    first=opt(PLAN/'R1_decision.json');pred=opt(PLAN/'R1_prediction.json')
    full=[x for x in b['items'] if x['kind']=='full'];short=[x for x in b['items'] if x['kind']=='short']
    times=[z['seconds']/60 for z in full if z.get('state')=='solved']
    n_ok=sum(1 for x in starters if x['ok'])
    live=phase=='front'
    screens()
    if not (FIG/'impact.png').exists():impact()
    if not (FIG/'preselect.png').exists():screen_chart(starters)
    if first.get('projection_tested'):
        effect=f"第 1 步修正相对未修正的推进损失为 {first['cost_in_D']:+.5f} mm/周期。三项风险降低量依次为 {nums(first['risk_reduction'],'+.3g')}。负值表示加重。"
    elif first:effect='本步投影没有产生第二个可独立比较的构型，未测得投影收益。'
    else:effect='尚未得到同亲本、同幅度的两件实测。'
    if first:
        gain=first['rows'][-1]
        how=f"第 1 步 {gain['id']} 预测与实际 ΔD 分别为 {pred['candidates'][-1]['change'][0]:+.5f}、{gain['actual'][0]:+.5f} mm/周期。"
    else:how='四个方向已按真实位移封存，未验收的组合不得作为优化成果。'
    cost=f"整程已完成 {len(times)} 件，单件平均 {np.mean(times):.1f} 分钟，含并发等待资源的影响。" if times else '整程用时待实测。'
    state='阶段记录' if live else '本轮结束'
    lines=[]
    def add(s):lines.append(s.strip())
    add(f"# MAG-015　从装配到 COMSOL 验收\n\n**{state}**　{now()}　·　{S['model']}　·　主例 {name}　·　[任务书](TASK_MAG_015.md)　·　[方法与复算](METHOD.md)　·　[复核记录](study/preflight.json)")
    add(md(['算法环节','下一版具体做法','决策证据','未验证项'],[
        ['初始构型','保留可平移的独立横截面。固定底部覆胶和每条脱模射线的单区间。',f"自研初筛 {n_ok}/{len(starters)} 件可行，持续侧滑 {selection['persistent']} 件。S00 首次 COMSOL 落地最小 J 为 {hit['J_min']:.3f}。",'同源起点，未比较完全对称组，未扩域。'],
        ['梯度与部件变化','用实际表面移动量度量外壳、双芯、PCB 和电池方向。每次改形后重新修复并量测。',how,'单侧斜率只代表局部，混合方向内部和未测方向不能归因。'],
        ['投影与验收','在已测子空间投影。接近干预线时检验风险，始终用完整正算作硬验收。',effect,'方向差分同时读取风险，省略风险读数不会节省求解。原生伴随下何时可省反传仍未验证。'],
        ['解释与成本','复用广义 α 下的 COMSOL 方向差分，保存预测后独立验证。','原生伴随试验被广义 α 求解器拒绝。'+cost,'未完成 BDF 同设置验向，无逐点梯度和实物证据。']]))
    add("""```text
生成独立横移场与器件位姿，修复体积、连通、覆盖与胶桥
仅用自研初筛选主例，冻结同一背景网格、低占比名单和物理输入
先短算验落地，再从静止完成 COMSOL 第 0 步，失败即停
对每一轮
    按剩余额度封存可行方向，逐一 COMSOL 整程，测推进及全部风险
    对关键切换或近噪声方向按额度补反向，剔除不可靠分量
    用实际位移 Gram 矩阵白化，向体积切空间和风险半空间投影
    两种方向分别修复，匹配实际幅度，用修复后变化计算预测并封存
    以同设置独立正算，按硬条件和超过噪声的真实增益决定是否接受
    无可接受修正或预计超时即停，再迭代必须从新亲本重新测量
```""")
    if stop:add('**停止记录**　'+stop['error']+'。见 [现场记录](study/stop.json)。')
    if finish:add(f"最后保留的构型为 **{finish['last_accepted']}**。后续候选的接受情况见下表。[结束状态](study/end.json)")
    if live:add('这是时间点快照，未完成的 COMSOL 算例不计分。后台按同一预算继续，结束时会重建报告。')
    add('## 起点选择与真实装配')
    add(f"两个输入族来自同源的 019 和 037。将三场独立横移并改变电池姿态和 PCB 底面位置。首次补体积时有 5 件出现孤立芯片段，限制补偿到自身连通区附近。随后以壳体距离和器件间距修复胶桥。S04 仍低于成品目标，未进入运动筛选。共 {selection['count']} 次自研初筛、零反传，历时 {selection['elapsed']:.1f} s。先剔除侧滑、侧翻或不能起步者，在计分窗横移小于 1 mm 的一组中优先净推进更高的 S00。")
    add(md(['初筛编号','原场','D（初筛）','侧倾峰值 °','横移峰值 mm','持续侧滑','最小胶桥 mm'],
        [[r['id'],restore(r['id'])[0]['parent'],f"{r['D']:.4f}",f"{r['peak_roll']:.3f}",f"{r['side']:.3f}",'是' if r['sustained'] else '否',f"{restore(r['id'])[2]['geometry']['min_gap']:.3f}"] for r in starters if r['readable']]))
    add('![初筛几何](figures/starters.png)\n\n![初筛运动](figures/preselect.png)\n\n![修复过程](figures/repair.png)')
    add('[初次生成](study/initial_islands.csv) · [胶桥修复前](study/before_bridge.csv) · [修复后](study/generation.csv) · [初筛](study/screening.csv) · [选择记录](study/selection.json)')
    add(f"主例纯胶 {g['gel']:.3f} mm³，两芯 {nums(g['cores'],'.3f')} mm³。最小采样胶桥 {g['min_gap']:.3f} mm，较成品目标余 {g['trial_margin_mm']:.3f} mm。PCB 中心 ({nums(d['Q'][1])}) mm，下面连续覆胶 1.5 mm。电池中心 ({nums(d['Q'][0])}) mm，绕 X、Z 的旋转向量分量为 {nums(d['tilt_deg'])}°。双芯磁角 {nums(d['angles'],'.3f')}°，本案例固定。引线仅检查连通路径，未进行制模试验。")
    add("## COMSOL 独立证据")
    add(f"共用 {imp['vertices']} 个节点、{imp['hexes']} 个六面体、{imp['stable']} 个低占比稳定化单元。五相总质量 {imp['mg']/1000:.5f} g，惯量张量与高分辨材料积分及解析刚件的相对差 {imp['relative_inertia']:.3%}。着地短算 {hit['frames']} 帧，{hit['first_peak_ms']} ms 的承载峰为 {hit['peak_support']:.3f} 倍体重，电池、PCB 最大形状偏差 {nums(hit['peak_shape'],'.4f')} mm。此时磁场尚未启动。")
    add('![着地](figures/landing.png)\n\n![短算核对](figures/impact.png)')
    add('本机 COMSOL 6.1.0.252 报告优化许可可用。单控制量把两套五相表和接触分层表之差显式传入弱式。3 ms 终端质心试验进入灵敏度求解，原生求解器明确拒绝广义 α 解析灵敏度。采用同设置方向差分。未把短程或自研梯度用作整程依据。[控制量检验](study/sensitivity_input.json) · [原生返回](study/runs/sensitivity.json) · [官方指南第 33 页](https://doc.comsol.com/6.1/doc/com.comsol.help.opt/OptimizationModuleUsersGuide.pdf#page=33)')
    add('### 从第 0 步开始的验收')
    if rows:
        add(md(['整程','D','侧倾均方','横漂均方','弱承载','支撑比','硬验收或未过项'],
          [[r['label'],f"{r['D']:.5f}",f"{r['tilt']:.3g}",f"{r['lateral']:.3g}",f"{r['weak']:.3g}",f"{r['support']:.3f}",issues(r['issues'])] for r in rows]))
    else:add('整程尚无可用记录。')
    if baseline:
        add(f"第 0 步四周期净推进分别为 {nums(baseline['cycles'])} mm，各周期累计回滑分别为 {nums(baseline['backtrack'])} mm。90 ms 短算与整程相同时刻节点差最大为 {baseline['impact_repeat_mm']:.3g} mm。")
        add(f"在 4–8T 内，S00 平均每周期四个时段的有符号推进依次为 {nums(baseline['phases'],'+.4f')} mm，主要前进发生在 0–30 ms，30–60 ms 和 90–120 ms 有净回退。各周期的横漂依次为 {nums(baseline['drift'],'+.4f')} mm，侧倾峰值为 {nums(baseline['per_cycle_roll'],'.4f')}°。两者逐周期增加，尚未达到持续侧滑和侧翻判据。")
        add(f"第 0 步三个风险均低于干预线，160 帧计分支撑样本中低于体重 10% 的有 {baseline['weak_frames']} 帧。全程最大侧倾 {baseline['roll_deg']:.4f}°，计分窗横移峰值 {baseline['peak_side']:.4f} mm。净推进只取全质量质心，不能用单个局部接触点代替。[基线验收明细](study/checks/baseline.json) · [节点和积分轨迹](study/tracks/baseline.npz)")
    steps=[];pairs=[]
    if baseline:
        steps.append(('第 0 步',baseline,None))
        pairs.append(('第 0 步',name,'baseline'))
    for j in (1,2):
        plan=opt(PLAN/f'R{j}_directions.json')
        if not plan:continue
        describe_round(add,j,plan,steps,pairs)
    if steps:
        progress(steps)
        add('![逐周期](figures/cycles.png)')
        if len(steps)>1:add('![逐步预测对比](figures/steps.png)')
        replay(pairs,'replay')
        add('![同尺度构型](figures/replay.png)\n\n![同步回放](figures/replay.gif)')
        add('以真实 3D 节点位移移动间隔 0.5 mm 的参考截面后取投影并集。磁芯箭头跟随材料点，电池黑线是磁轴投影。所有对照共用坐标和场相位，显示 4–8T，每 6 ms 一帧。刚件采用 12 MPa 黏合相近似，形状偏差由材料标记点相对最佳刚体拟合计算。')
    add('## 算例与预算')
    add(md(['算例','帧','最小 J','主体最小 J','器件形变峰 mm','缩步数','非线性失败计数','用时 min'],
        [[r['label'],r['frames'],f"{r['min_J']:.4f}",f"{r['min_dense']:.4f}",nums(r['peak_shape'],'.4f'),r['reductions'],r['nl_fail'],f"{r['elapsed_s']/60:.1f}"] for r in checks]))
    elapsed=(time.time() if live else max(t.get('epoch',0)+t.get('seconds',0) for t in b['items']))-b['epoch']
    add(f"COMSOL 首次预留 {b['start']}，已计短算 {len(short)}/3，整程 {len(full)}/12，含失败和在途预留。自首次启动至{'快照' if live else '末次求解结束'}共 {elapsed/60:.1f} 分钟，预算 300 分钟。{cost} 并发任务秒数不能相加作为墙钟。")
    add('[实际预算](study/budget.json) · [计时](study/cost.csv) · [全部验算](study/checks.csv) · [部件与改动](study/moves.csv) · [可重读材料和位姿](study/design) · [COMSOL 轨迹](study/tracks) · [冻结设置](study/frozen.json)')
    if rows:add('[整程指标](study/outcomes.csv) · [逐周期](study/cycles.csv)')
    if first:add('[差分贡献与误差](study/credits.csv)')
    write(ROOT/'README.md','\n\n'.join(lines)+'\n')
    log('report ready',phase,len(rows))

def describe_round(add,j,plan,steps,pairs):
    pred=opt(PLAN/f'R{j}_prediction.json')
    dec=opt(PLAN/f'R{j}_decision.json')
    slopes=opt(PLAN/f'R{j}_slopes.json')
    add(f"### 第 {j} 步　亲本 {plan['parent']}")
    add(f"实测位移内积矩阵条件数 {plan['condition']:.3f}。[方向与几何冻结记录](study/plans/R{j}_directions.json)")
    add(md(['方向','修复后 RMS mm','峰值 mm','最小胶桥 mm','修复前体积误差 mm³','实际变动'],
        [[DIRS[r['dir']],f"{r['rms']:.5f}",f"{r['peak']:.4f}",f"{r['geometry']['min_gap']:.3f}",
        f"{r['repair'].get('shell_raw_mm3',r['repair'].get('core_raw_mm3',0)):+.3f}",movement(r['name'],plan['parent'],r['parts'])] for r in plan['rows']]))
    if slopes:
        add('下表为 COMSOL 实测的单侧方向斜率，各列除以实际面积加权位移范数。风险顺序为侧倾均方、横漂均方、弱承载损失。保留项还受推进信号可靠性限制。')
        add(md(['方向','推进/mm','侧倾/mm','横漂/mm','弱承载/mm','通过分量检查'],
            [[DIRS[r['dir']],*[f'{u[k]:+.4g}' for u in slopes['measured_per_mm']], '、'.join(NAMES[i] for i,v in enumerate(slopes['usable']) if v[k]) or '无'] for k,r in enumerate(plan['rows'])]))
        add(f"[方向斜率](study/plans/R{j}_slopes.json) · [切换与反向复核](study/plans/R{j}_review.json)")
        if slopes['reverse']:
            v=slopes['reverse']
            add(f"{v['id']} 复核 {DIRS[plan['rows'][v['axis']]['dir']]}。按相同步幅换算，正侧与负侧推进差分别为 {v['positive_secant'][0]:+.5f}、{v['negative_secant'][0]:+.5f} mm/周期。未通过同号、信号与曲率检查的分量不进入模型。")
    if not pred:return
    proj=pred['projection'];active='、'.join(proj['active']) or '无'
    add(f"预测封存于 {pred['at']}。活动约束为 {active}，投影前后夹角 {proj['angle']:.2f}°，修正比例 {proj['kkt']['correction']:.1%}。[封存预测](study/plans/R{j}_prediction.json)")
    if pred['same']:add('投影后方向相同，复用一次验收。这个案例不能估计风险修正收益。')
    if pred['stalled']:add('修正量抵消了几乎全部可用步长，只保留未修正对照。')
    if not dec:return
    view=[];r0=readout(pred['source'])
    for t,r in zip(pred['candidates'],dec['rows']):
        q=readout(r['label'])
        accepted=dec['accepted']==r['label']
        verdict='接受' if accepted else ('仅对照' if r['admissible'] else '拒绝')
        role='未修正' if t['role']=='free' else '修正'
        tag=f"{j} · {role} · {verdict}"
        if not any(x[-1]==q['label'] for x in pairs):
            steps.append((tag,q,t));pairs.append((tag,q['name'],q['label']))
        view.append([t['name'],f"{t['rms']:.5f}",f"{t['peak']:.4f}",f"{t['change'][0]:+.5f}",f"{r['actual'][0]:+.5f}",f"{r['noise']:.5f}",verdict,issues(r['issues'])])
        add(f"**{t['name']}**　{movement(t['name'],plan['parent'],t['parts'])}。实测风险变化为 {nums(r['actual'][1:],'+.3g')}，修复后不在已测位移子空间内的范数占 {t['unexplained_norm']:.1%}。四个 30 ms 时段相对亲本的位移差为 {nums(np.subtract(q['phases'],r0['phases']),'+.4f')} mm。")
    add(md(['构型','RMS mm','峰值 mm','预计 ΔD','实际 ΔD','增益门槛','决定','硬条件与噪声'],view))
    if dec['projection_tested']:
        add(f"同亲本修正相对未修正损失 {dec['cost_in_D']:+.5f} mm/周期。侧倾、横漂及弱承载风险的降低量为 {nums(dec['risk_reduction'],'+.4g')}。负的降低量说明该项风险反而上升。")
    add(f"[接受判据与逐项误差](study/plans/R{j}_decision.json)　·　每行按自身最大绝对量着色。一个方向可以同时移动多个表面，不能再拆成逐点梯度。")
    contributions(pred,dec);change(pred)
    add(f"![贡献图](figures/R{j}_credits.png)\n\n![位移图](figures/R{j}_geometry.png)")
def movement(name,parent,parts):
    a=restore(parent)[0];b=restore(name)[0]
    bits=[]
    if parts[0]['rms']>1.e-8:bits.append(f"壳外扩峰 X={parts[0]['add'][0]:.1f}，内收峰 X={parts[0]['remove'][0]:.1f} mm")
    if parts[1]['rms']>1.e-8:bits.append(f"芯 1 / 2 体积 {parts[1]['delta_mm3']:+.2f} / {parts[2]['delta_mm3']:+.2f} mm³")
    for k,lab in [(1,'PCB'),(0,'电池')]:
        v=np.subtract(b['Q'][k],a['Q'][k])
        if np.linalg.norm(v)>1.e-8:bits.append(f"{lab} 平移 ({nums(v,'+.3f')}) mm")
    diff=np.subtract(b['tilt_deg'],a['tilt_deg'])
    if np.linalg.norm(diff)>1.e-8:bits.append('电池旋转向量增量 ('+nums(diff,'+.3f')+')°')
    return '，'.join(bits) or '保持'
if __name__=='__main__':
    if sys.argv[1:] not in (['front'],['final']):raise ValueError('front or final')
    render(sys.argv[1])
