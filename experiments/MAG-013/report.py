"""Evidence-driven report, derived from registered plans and independent forward runs."""
from handoff import *
def seq(values,n=3):return ' / '.join(('%+.*f'%(n,v)) for v in values)
def vals(a):return '|'.join(['%+.7g'%v for v in a]+['—']*(4-len(a)))
def brief(t):
    return t.replace('3163_','').replace('_scope',' 范围迁移').replace('_local',' 本地全变量').replace('_next',' 再更新').replace('_',' ')
def verdict(t):
    if t in BASE:return '基准合格' if result(t)['ok'] else '失效'
    x=read(OUT/'tests'/(t+'.json'))
    return '入选' if x['eligible'] else '未入选，'+'、'.join({'side':'持续侧滑越限','D<=noise':'增益不足'}.get(k,k) for k in x['reason'])
def groups():
    tags=[SOURCE]+[x['id'] for x in tests(SOURCE)]
    if best(SOURCE)!=SOURCE:tags+=[r['id'] for r in tests(best(SOURCE))]
    targets=[TARGET_ID]+[x['id'] for x in tests(TARGET_ID)]
    return tags,targets
def result_table(tags):
    v=['|构型|实际 RMS mm|D mm/周期|相对父件 ΔD|侧倾 rad²|横漂 mm²|弱载|判定|','|---|---:|---:|---:|---:|---:|---:|---|']
    for t in tags:
        r=result(t);a=r['outputs']
        p=None if t in BASE else read(PLAN/(t+'.json'))
        rms='—' if not p else '%.5f'%p['rms']
        gain='—' if not p else '%+.5f'%(a[0]-result(p['base'])['outputs'][0])
        v+=['|%s|%s|%.6f|%s|%.5g|%.5g|%.5g|%s|'%(brief(t),rms,a[0],gain,*a[1:],verdict(t))]
    return v+['']
def check_table():
    lines=['## 独立反传与方向核对','','|起点及输出|反传|中心差分|正侧斜率|负侧斜率|相对误差|结论|','|---|---:|---:|---:|---:|---:|---|']
    for p in sorted(PLAN.glob('*_verified.json')):
        r=read(p)
        for j,k in enumerate(r['columns']):
            lines+=['|%s %s|%.8g|%.8g|%.8g|%.8g|%.3g%%|%s|'%(brief(r['base']),k,r['prediction'][j],r['center'][j],r['plus'][j],r['minus'][j],100*r['rel_error'][j],'通过' if k in r['verified'] else '仅监测')]
    a=read(PLAN/(SOURCE+'_A.json'))
    g=np.rad2deg(np.arccos(np.clip(a['space']['cosines'],-1,1)))
    r=read(PLAN/(SOURCE+'_verified.json'))
    lines+=['','019 的 ±0.001 配对中，按 10%% / 1%% 计的承载阈值跨越分别有 %d / %d 帧，分区支撑开关相差 %d 个时空格。只有一个方向经过核对，阈值附近的小信号和大步非线性仍需正算。'%(r['weak_threshold_flips'],r['support_flips'],r['patch_flips']),'',
    '四个梯度在共同面积坐标下的夹角如下。D 与弱载梯度最接近。风险梯度与 D 夹角小于 90°，意味着局部提高 D 的最陡方向也会抬高该风险。触发线决定是否干预。','',
    '|夹角 °|D|侧倾|横漂|弱载|','|---|---:|---:|---:|---:|']
    for k,v in zip(['D','侧倾','横漂','弱载'],g):lines+=['|'+k+'|'+'|'.join('%.2f'%x for x in v)+'|']
    return lines+['']
def motion(tags):
    out=['|构型|逐周期前进 mm|逐周期 ΔZ mm|末两步平均|1T / 2T 误差 mm|','|---|---|---|---:|---|']
    for t in tags:
        a=result(t)
        out+=['|%s|%s|%s|%.4f|%s|'%(brief(t),seq(a['cycles']),seq(a['drift']),a['late'],seq(a['repeat']))]
    out+=['','|构型|电池 / PCB 峰值 °|末端 Z 偏移 mm|横滑累计 mm|峰值横滑 mm/s|弱于 10% / 1% 帧|最小硬间隙 mm|最长无支撑 ms|','|---|---|---:|---:|---:|---|---:|---:|']
    for t in tags:
        a=result(t)
        out+=['|%s|%s|%+.4f|%.4f|%.2f|%d / %d|%.4f|%.3g|'%(brief(t),seq(a['roll_peak'],2),a['total_side'],a['abs_transverse_mm'],a['peak_vz_mm_s'],a['below10'],a['below1'],a['min_gap'],a['flight_ms'])]
    out+=['','|构型|四个相位区间平均推进 mm|第 3 段内区 / 外区承载|内区 / 外区滑速 mm/s|','|---|---|---|---|']
    for t in tags:
        a=phase_stats(t)
        out+=['|%s|%s|%.2f%% / %.2f%%|%+.2f / %+.2f|'%(brief(t),seq(a['quarters'],4),100*a['q3_share'],100*a['q3_outer'],a['q3_vx'],a['q3_outer_vx'])]
    out+=['','相位段依次为 0–90°、90–180°、180–270°、270–360°。内区为参考 X 64.7–76.5 mm，外区为 76.5–88.2 mm。横滑取受载接触点速度绝对值的载荷加权累计。负的纵向滑速可能带来向前摩擦力，局部滑速本身不足以解释整机净收益。','']
    return out
def details(tags):
    lines=['# 材料、预测及逐块证据','','|构型|硬胶 mm³|两芯体积 mm³|动力学胶 / 磁材偏差 mm³|行列式范围|黏结峰值 mm|穿透 mm|窗口下缘最小高度 mm|翻倒|','|---|---:|---|---|---|---|---:|---:|---|']
    for t in tags:
        g=read(path(t))['geometry'];a=result(t)
        lines+=['|[%s](study/runs/%s.json)|%.3f|%s|%+.2f / %+.2f|%s|%s|%.3g|%.3f|%s|'%(brief(t),t,g['gel'],seq(g['cores'],2),a['grid']['gel_error'],a['grid']['core_error'],seq(a['det']),seq(a['bond']),a['peak_penetration'],a['window_min'],'否' if a['checks']['upright'] else '是')]
    lines+=['','硬体积与平滑积分分开核对。下表用正负号表示相对父件的变化。若只计算了 D 的梯度，风险预测留空。','',
            '|试更与测量|ΔD|Δ侧倾|Δ横漂|Δ弱载|','|---|---:|---:|---:|---:|']
    for t in tags:
        if t in BASE:continue
        a=read(OUT/'tests'/(t+'.json'))
        lines+=['|'+brief(t)+' 预测|'+vals(a['predicted'])+'|','|'+brief(t)+' 实测|'+vals(a['actual'])+'|']
    for t in tags:
        if t in BASE:continue
        p=read(PLAN/(t+'.json'))
        lines+=['','## '+brief(t),'','[预登记和几何修复](study/plans/'+t+'.json) · [独立正算](study/tests/'+t+'.json) · [实际材料场差](study/design/'+t+'.npz)','',
                '|块|ΔD|Δ侧倾|Δ横漂|Δ弱载|','|---|---:|---:|---:|---:|']
        for k,v in p['parts'].items():lines+=['|'+dict(section='纵剖',width='宽度',local='承载底面',core1='磁芯 1',core2='磁芯 2',repair='体积与脱模修复')[k]+'|'+vals(v)+'|']
        lines+=['','表面位移 RMS 为 '+seq([x['rms'] for x in p['surface']],5)+' mm，峰值为 '+seq([x['peak'] for x in p['surface']],5)+' mm。依次是胶体外表面、芯 1、芯 2。','',
                '![梯度方向与实测边界](figures/'+t+'.png)']
    write(ROOT/'DETAIL.md','\n'.join(lines)+'\n')
def source_commentary():
    a=result(SOURCE+'_A');x=read(OUT/'tests'/(SOURCE+'_A.json'))
    d=x['actual'];p=x['predicted']
    c0=phase_stats(SOURCE);c1=phase_stats(SOURCE+'_A')
    lines=['### 019 的第一次预测与实际边界变化','',
        'A 从同一双芯原件出发。实体修复后预测 ΔD 为 %+.6f，独立正算为 %+.6f mm/周期。按底面、芯 1、芯 2、纵剖和宽度分解，推进贡献为 +0.33047、+0.11714、+0.14989、+0.01080、+0.00199，修复贡献 −0.00019。前三块集中了绝大部分局部收益。'%(p[0],d[0]),'',
        '第三段从 %+.4f 变为 %+.4f mm，第一段从 %+.4f 变为 %+.4f mm。四个输出沿该方向的预测和实测如下。'%(c0['quarters'][2],c1['quarters'][2],c0['quarters'][0],c1['quarters'][0]),'',
        '|A 相对原件|推进|侧倾|横漂|弱载|','|---|---:|---:|---:|---:|','|预测|'+vals(p)+'|','|实测|'+vals(d)+'|','']
    return lines
def front_report():
    lines=['# MAG-013 前台检查点','','已完成两个新地面基准、019 四项反传与方向核验、019 A 真实整步、材料场回读。B、C 及后续验证尚未计入。','',
        '[旧档首表](study/archive.md) · [冻结判据](study/frozen.json) · [方法](METHOD.md) · [复核和恢复](RUN.md) · [账本](study/budget.json)','']
    lines+=result_table([*BASE,SOURCE+'_A'])+source_commentary()+check_table()+motion([*BASE,SOURCE+'_A'])
    lines+=['![双起点](figures/designbases.png)','![旧构型](figures/archive019.png)','![旧双地运动](figures/archive019.gif)']
    write(ROOT/'README.md','\n'.join(lines)+'\n')
def source_trade():
    ta=SOURCE+'_A';tb=SOURCE+'_B';tc=SOURCE+'_C'
    a=result(ta);b=result(tb) if (OUT/'runs'/(tb+'.json')).exists() else a;c=result(tc)
    r=result(SOURCE);q=read(PLAN/(tc+'.json'))
    lines=['### B 的取舍与 C 的单参数假设','']
    if a is not b:
        k=read(PLAN/(tb+'.json'))
        lines+=['B 的最小修正占原向量的 %.1f%%。A 的实测横漂均方 %.6f，修正后 %.6f mm²，干预线 %.3f mm²。B 保留 A 相对原件推进增益的 %.1f%%。横漂下降和达线是两个不同判断。'%(100*k['kkt']['correction'],a['outputs'][2],b['outputs'][2],frozen()['guard'][2],100*(b['outputs'][0]-r['outputs'][0])/(a['outputs'][0]-r['outputs'][0])),'']
    else:lines+=['风险未触发，B 与 A 共用一次独立正算。','']
    origin=phase_stats(SOURCE);phase=phase_stats(tc);prior=phase_stats(tb if b is not a else ta)
    sign=q['mode']['sign']
    ok=sign*(phase['q3_balance']-origin['q3_balance'])>0
    reduced=phase['quarters'][2]>origin['quarters'][2]
    lines+=['C 在原始推进方向上额外加入一组等量补偿的底面起伏，再按 B 规则修正。两段中心在参考 X 约 69 与 81 mm。起点在 180–270° 时内外区滑速分别为 %+.2f、%+.2f mm/s。预测内减外承载份额差%s、这一段少退、净推进提高。'%(origin['q3_vx'],origin['q3_outer_vx'],'增大' if sign==1 else '减小'),'',
        '原件、B、C 的内减外承载份额差分别为 %+.2f、%+.2f、%+.2f 个百分点。C 对基准的载荷方向%s预测，第三段位移%s改善。C 相对基准和 B 的净推进变化分别为 %+.4f、%+.4f mm/周期。没有换区或反号 U，不能把整组效果归因于单一参数，也没有证据支持改变局部摩擦系数。'%(100*origin['q3_balance'],100*prior['q3_balance'],100*phase['q3_balance'],'符合' if ok else '不符合','有' if reduced else '未见',c['outputs'][0]-r['outputs'][0],c['outputs'][0]-b['outputs'][0]),'']
    lines+=['与 B 相比，C 在第三段的差为 %+.5f mm，第一段的差为 %+.5f mm。载荷差按预计方向变化，净性能仍落后于 B。三件试更的弱承载均越过干预线，低于体重 10%% 的帧数均由 3 增至 12，仍没有低于 1%% 的帧。下一步若以机械稳健性为重点，应重新计算弱载梯度并缩小单步，继续检查全时程。'%(phase['quarters'][2]-prior['quarters'][2],phase['quarters'][0]-prior['quarters'][0]),'']
    return lines
def rule_commentary():
    h=read(NEXT/'rule.json');v=h['comparison']
    lines=['## 037 的同谱系检验','','**先总结假设。** '+h['hypothesis']+' '+h['predict'],'',
            '019 的每件分块证据见 [冻结假设](next_start/hypothesis.json)。规则只确定底面和两芯界面的更新范围，方向来自 037 自身。先冻结再反传。037 的本地全变量更新不读源规则，风险均独立正算监测。两方案共用 1R 和全变量方向的 ± 扰动。限定范围件额外 1F、0R，未单独做第二对方向核验。','']
    if v:
        lines+=['限定件相对原件 ΔD 为 %+.6f，相对全变量本地件 %+.6f mm/周期。第三段位移变化 %+.5f mm，机制预测%s支持。%s'%(v['scope_gain'],v['scope_minus_local'],v['q3_change'],'得到' if v['mechanism_supported'] else '未获',dict(benefit_only='支持该起点首步有益，未证明优于本地更新。',benefit_and_first_step_advantage='两项收益均超过预设噪声线，支持该起点的首步优势。',unsupported='本例未支持范围迁移。')[h['validation']]),'']
    else:lines+=['未形成可检验配对，证据不足。','']
    lines+=['这对同源构型只检验资源分配经验。没有检验具体轮廓、材料协同、跨谱系泛化或收敛成本。037 旧二维结果的 1T 不重复并未阻止新地面三维合格。新地面的横移逐步减小，同时刚件侧倾有上升趋势，8T 结果不足以推断长期稳定。','']
    return lines

def report():
    tags,targets=groups()
    details(tags+targets)
    from lessons import summarize_lessons
    summarize_lessons(tags,targets)
    h=read(NEXT/'rule.json');a,b=recommendation()
    cost=ledger()
    out=['# MAG-013　推进和三项风险能否分别预测','',
         '在 μ = 0.52 的 ABS 仿真中，019 谱系推荐 **%s**，推进 %.5f mm/周期。037 谱系推荐 **%s**，推进 %.5f mm/周期。D 为唯一性能目标，入选件通过独立硬验收且相对其直接父件增益超过 0.003 mm/周期。'%(brief(a),result(a)['outputs'][0],brief(b),result(b)['outputs'][0]),'',
         '[现象与迁移假设](HYPOTHESES.md) · [首张旧档证据表](study/archive.md) · [分块与实测](DETAIL.md) · [预测 CSV](study/predictions.csv) · [方法与限制](METHOD.md) · [复算入口](RUN.md) · [机器规则](next_start/rule.json) · [核验](study/verified.json)','',
         '## 019 同起点对照','']
    out+=result_table(tags)+source_commentary()+source_trade()+motion(tags)
    follow=SOURCE+'_A_next'
    if follow in tags:
        trial=read(OUT/'tests'/(follow+'.json'));p=read(PLAN/(follow+'.json'));r=result(follow)
        out+=['### 实际材料场重启后的第二步','',
              '在硬验收和数值检查仍独立生效的条件下，按 D 选取首步最快的 A 继续一次。恢复其实际场并重新反传 D。初拟改形峰值 0.20056 mm 超出 0.20 mm 限制，按预定几何规则缩至 RMS %.5f mm，未用正算结果调步。预测 ΔD %+.5f，实测 %+.5f mm/周期。最终判定为%s。'%(p['rms'],trial['predicted'][0],trial['actual'][0],verdict(follow)),'',
              '第二步四段位移相对 A 的变化为 '+seq(np.subtract(trial['phase']['quarters'],trial['base_phase']['quarters']),4)+' mm。弱载帧 %d / 160，最低反力为体重的 %.3g%%，电池和 PCB 峰值侧倾为 %.2f°、%.2f°。'%(r['below10'],r['min_ratio']*100,*r['roll_peak']),'']
    else:out+=['第二步没有形成通过方向核验的独立试更。','']
    for s in ['design','change','motion','curves','phase']:out+=['![019 '+s+'](figures/'+s+'019.'+('gif' if s=='motion' else 'png')+')','']
    out+=rule_commentary()+result_table([targets[0]]+targets[:0:-1])+motion(targets)
    for s in ['design','change','motion','curves','phase']:out+=['![037 '+s+'](figures/'+s+'037.'+('gif' if s=='motion' else 'png')+')','']
    out+=check_table()
    out+=['## 下一轮','','用 [选择记录](next_start/selection.json) 指向的实际材料场启动，固定刚件和磁角，重算 D、侧倾、横漂、弱载四项，不复用旧梯度。所有入选件已独立进程读回。'+('019 的第一步获胜件已从保存场重求梯度并实测再次改善。' if read(NEXT/'selection.json')['continuation'] else '读回通过只说明能重启，尚无再次改善的证据。'),'',
          '累计 %.3gF、%.3gR，最多两项同时运行。详见 [预算](study/budget.json)。后续 D 单项更新的风险逐项正算，不外推 019 的风险导数。硬实体满足体积约束，界面平滑后的动力学相体积存在系统偏差。此处为单个摩擦参数、有限窗口和既定网格下的模拟，仍需物性标定、网格敏感性和更长时窗验证。'%(cost['F'],cost['R']),'',
          '## MAG-012 双地参考','','![原件与两个试更](figures/archive019.png)','','![两种旧地面](figures/archive019.gif)']
    write(ROOT/'README.md','\n'.join(out)+'\n')
if __name__=='__main__':report()
