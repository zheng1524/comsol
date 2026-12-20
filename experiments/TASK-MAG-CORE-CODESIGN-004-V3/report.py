"""Create the Chinese assessment from receipts only. Never initiate a solve."""
from audit import table,audit
from native import *
from tables import contrast,evidence,training,core_rows
from geometry import reference
import plots
def fmt(x):
    return '—' if x is None else f'{x:+.6g}'
def pairstr(v):
    return '('+', '.join(f'{j:.6g}' for j in v)+')'
def write():
    tab=table();costs,fr=evidence(tab);training(tab);diff=contrast(tab)
    verified=audit()
    put(OUT/'audit.json',verified)
    plotdir='results/figures/'
    plots.checks_figure(tab)
    status=read(OUT/'status.json') if (OUT/'status.json').exists() else dict(phase='precheck')
    p=read(OUT/'tooling.json') if (OUT/'tooling.json').exists() else None
    lines=['# MAG-004 V3　独立磁芯的布局与方向联合设计','']
    add=lines.append
    if p:
        add('## 共用工装的装配参数')
        add('')
        add('|机型·芯|X / Y (mm)|V (mm³) · 占比|长 / 直段厚 / 中心厚 (mm)|单侧挡块距离 · 格数|磁向|磁矩 (A·m²)|')
        add('|---|---:|---:|---:|---:|---:|---|')
        for s in p['plans']:
            for c in core_rows('',s['after']):
                add('|K%d·%d|%.2f / %.2f|%.3f · %.2f%%|%.2f / %.3f / %.3f|%.2f · %d|%d°|%s|'%
                  (s['k'],c['core'],c['X'],c['Y'],c['volume'],100*c['share'],c['length'],c['base_thickness'],
                   c['center_thickness'],c['stop_mm'],round(c['stop_mm']/.05),c['angle_deg'],pairstr([c['mx'],c['my']])))
        add('\n每台磁材 96 mm³，整机设计质量 886.95 mg，Z=0。挡块每侧 0.05 mm 一格。')
        add('\n|机型|磁材质心 / 整机质心 (mm)|净磁矩 (A·m²) · 模比 · 方向|角度种数 / 芯定位次数|最小间距 / 侵蚀后 (mm)|')
        add('|---|---|---|---|---|')
        for s in p['plans']:
            r=s['stats'];cl=s['clearance']
            deg='未定义' if r['net_deg'] is None else f"{r['net_deg']:.2f}°"
            add(f"|K{s['k']}|{pairstr(r['mag_cm'])} / {pairstr(r['cm'])}|{pairstr(r['net'])} · {r['ratio']:.5f} · {deg}|{len(set(s['after']['n']))} / {s['k']}|{cl['cover']:.4f} / {cl['erosion']:.4f}|")
        add(f"\n投影采用 β={p['beta']}、γ={p['gamma']}、总长 {p['N']} 格。形状折中、布局回退和刻度误差共同影响 I−O。")
        if p['gamma']==0:add('布局已回退至起点，自由布局收益未能保留。')
        centers=read(OUT/'centers.json')
        add(f"\n实际有效方向为 {centers['valid']}。{'仅作缩减或不完整探索。' if centers['exploratory'] else ''}各组有效秩见 [中心记录](results/centers.json)。")
        plots.assembly(p['plans']);plots.tooling(p);plots.dynamics(tab)
    else:
        add('尚未锁定共同工装。此页仅显示已有读数，不能据此判断芯数、位置与角度收益。')
    add(f"\n当前阶段为 {status['phase']}。{status.get('reason','')} 进度以 [调度状态](results/status.json) 和 [原始回执](results/attempts/) 为准。")
    add('\n## 同条件步长')
    add('\n单元格依次给出有符号步长 S、回滑 R（均为 mm/周期）及稳定前进标签。无效项保留在 [判据和诊断表](results/scores.csv)。')
    def show(key):
        if key not in tab:return '尚无回执'
        r=tab[key]
        if r.get('S') is None:return r['state']
        text=f"{fmt(r['S'])} / {r['R']:.5g} / {'是' if r['stable'] else '否'}"
        if 'alias' in r:text+=' 复用 '+r['alias']
        return text
    add('\n|芯数|B-P|B-A|R|P|A|O|I 数字对照|\n|---|---|---|---|---|---|---|---|')
    for k in (1,2,3):
        keys=[f'B{k}-P',f'B{k}-A']+[f'{c}-K{k}' for c in 'RPAOI']
        add('|%d|'%k+'|'.join('不设' if k==1 and 'A' in name else show(name) for name in keys)+'|')
    add('\nB 为原始五个对照。R 使用共同模具和参考布局。P、A、O 为同一实体的同向、交替与学习角。I 仅作独立终点名义对照。')
    if p:
        add('\n## 三项判断')
        for title,cond in [
             ('增加磁芯数的整机差异',lambda l,r:l[0]=='O' and r[0]=='O'),
             ('同向时改变布局的收益',lambda l,r:l[0]=='P' and r[0]=='R'),
             ('锁定布局后改变角度的收益',lambda l,r:l[0]=='O' and r[0] in 'PA')]:
            add('\n### '+title+'\n')
            add('|配对|名义 (mm/周期)|身长/周期|减步|加密|判定|\n|---|---:|---:|---:|---:|---|')
            for row in diff:
                if cond(row['left'],row['right']):
                    add(f"|{row['left']} − {row['right']}|{fmt(row['d0'])}|{fmt(row['body_lengths'])}|{fmt(row['dt'])}|{fmt(row['dh'])}|{row['status']}|")
        add('\n[全部差值](results/contrasts.csv) 按 O−B=(R−B)+(P−R)+(O−P) 核对。B、I 只有名义结果。单芯 P−R 只有位置项，其他 P−R 合并位置和体积分配。方向差包含净磁矩变化。芯数间结果还混有布局和方向变化，有限轮数不能证明最优芯数或各变量的独立因果效应。')
        add('\n|学习角方案|μ=0.18|0.35|0.55|最小步长|反转|稳定 / 有效 / 计划|\n|---|---:|---:|---:|---:|---|---|')
        for r in fr:
            flip='缺失' if r['reversal'] is None else '是' if r['reversal'] else '否'
            add(f"|K{r['k']}|{fmt(r['low'])}|{fmt(r['nominal'])}|{fmt(r['high'])}|{fmt(r['min3'])}|{flip}|{r['stable']} / {r['valid']} / 3|")
        add('\n仅 O 改变摩擦。R、P、A 的布局或方向增益没有摩擦鲁棒性证据。')
        candidates=[r['k'] for r in fr if r['stable']==3 and all(tab.get(f"O-K{r['k']}"+s,{}).get('stable') for s in ('-half','-fine'))]
        if candidates:add(f'\n通过名义、两项数值复核与两档附加摩擦稳定筛查的 O 方案芯数为 {candidates}。增加芯数或角度档位还需有可分辨的正收益。')
        else:add('\n尚无 O 方案同时取得五项稳定前进证据，暂不据此推荐增加芯数或额外角度。')
        add('\n![共用工装对照](results/figures/layouts.png)\n')
        for k in (1,2,3):
            if (plots.figs/f'phases-k{k}.png').exists():
                add(f'- {k} 芯的[同步四相位](results/figures/phases-k{k}.png)与[质心、滑移、曲率和支撑](results/figures/traces-k{k}.png)')
        add('\n[一套共用工装与装配顺序](manufacturing/README.md) · [刻度投影](results/tooling.json) · [实际探索](results/exploration.csv)')
    add('\n## 物理控制与预算')
    for key,text in [('CTRL-P1','自由磁芯'),('CTRL-P2','无场沉降'),('CTRL-P3','无摩擦双芯')]:
        r=tab.get(key,{})
        if r.get('state')!='ok':continue
        if key.endswith('1'):note=f"初态转矩 {r['torque']:.7g} N·m，角动量斜率 {r['slope']:.9g} N·m"
        if key.endswith('2'):note=f"漂移 {r['drift']:.4g} mm/周期，支撑 / 自重 {r['support']:.10g}"
        if key.endswith('3'):note=f"水平质心极差 {r['horizontal_range']:.4g} mm，测试转矩 {pairstr(r['initial_Y_test_torques'])} N·m"
        add('\n- '+text+'通过。'+note+'。')
    if (OUT/'repeat.json').exists():
        r=read(OUT/'repeat.json');add(f"- P4 步长差 {r['delta']:.4g} mm/周期，最大姿态差 {r['max_tilt_rad']:.4g} rad。")
    for key in ['B2-A','B3-A']:
        if 'readback' in tab.get(key,{}):
            mag=np.sum(tab[key]['readback']['mag'],axis=0);add(f'- {key} 实际回读净磁矩 {pairstr(mag)} A·m²。')
    add('\n![物理控制](results/figures/controls.png)')
    add(f"\n前向启动 {costs['attempts']}/100，累计 {costs['cumulative_s']/3600:.3f}/10 作业小时，CPU {costs['cpu_s']/3600:.3f} 小时，首末作业跨度 {costs['first_to_last_s']/3600:.3f} 小时，正式复用 {costs['alias']} 项。首次 P1 压力分量绑定错误，零时间步，已计费。唯一技术恢复已使用。已只读重开 P1 模型。")
    add('\n该模型为三维参考几何、分层积分的二维动力学。忽略面外形变、自场、磁芯间相互作用及场梯度。材料与工装精度未作本地实物校准。')
    add('\n[材料](MATERIALS.md) · [执行计划](PLAN.md) · [方法](METHOD.md) · [复现](REPRODUCE.md) · [总账](results/ledger.jsonl) · [逐轮更新](results/updates.csv) · [磁芯](results/cores.csv) · [审核](results/audit.json)')
    put(HOME/'README.md','\n'.join(lines)+'\n')
if __name__=='__main__':
    with Exclusive():write()
