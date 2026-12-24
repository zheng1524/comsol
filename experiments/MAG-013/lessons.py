"""Summary of observations, frozen scope, outcomes and disconfirming evidence."""
from handoff import *
import csv,io
def summarize_lessons(tags,targets):
    h=read(NEXT/'rule.json');a,b=recommendation()
    evidence=h['evidence']
    q3=phase_stats(SOURCE)
    change=read(PLAN/(SOURCE+'_A.json'))
    lines=['# 哪些经验值得带到另一构型','','## 从 019 得到的三个判断','',
        '1. **优先分配设计变量。** 019 的 A、B、C 沿实际改动方向，受载底面及两芯界面的绝对推进贡献占比分别为 '+ '、'.join('%.1f%%'%(r['share']*100) for r in evidence)+'。A 将约 %.2f mm³ 复材从芯 2 转至芯 1，底面约 X = 65–75 mm 处向下扩，电池下方和大 X 端局部回收。两芯角度、器件、窗口和总材料保持原约束。分块贡献是线性预测，未单独消融，不能断言两类变量缺一不可。'%change['surface'][1]['add_mm3'],'',
        '2. **横漂代价可以局部削减。** B 对 A 的冲突方向做最小修正后，横漂均方从 0.09952 降至 0.05213 mm²，保留 99.2% 的推进增益。受载点横滑累计从 2.301 降至 2.256 mm，改善幅度远小于质心横漂。要判定底面局部磨损或耗散，还要观察接触点滑动与切向力。','',
        '3. **局部载荷变化不保证整机增益。** 019 在第三段内区和外区的纵向滑速异号，说明不同接触区的相对滑动方向有别。C 的内外承载份额差相对 B 增大约 2.56 个百分点，但第三段推进几乎相同，第一段损失约 0.042 mm。C 的弱载损失更低，净推进仍低于 B。若进一步试验，宜分别登记相位内的载荷、速度和整周期净收益。','',
        '## 先冻结范围，再看 037','',
        '原始记录见 [冻结假设](next_start/hypothesis.json)。'+h['hypothesis']+' '+h['method']+' '+h['predict'],'',
        '用同一套已有程序分别传入全部变量和三个变量。两件共用目标一条 D 反传及一对全变量方向扰动，迁移本身额外 1F、0R。保留同一地面、材料、芯数、磁向、制造和风险验收。未复制源件的具体位移，未做新一轮形状搜索。','']
    if h['comparison']:
        transfer=TARGET_ID+'_scope';local=TARGET_ID+'_local'
        item=h['comparison']
        # Verify identity across the two original geometries before comparing signs.
        match=correspondence(fields(SOURCE)[1],fields(TARGET_ID)[1])
        assert match['matched'] and match['old_for_new']==[0,1]
        local_plan=read(PLAN/(local+'.json'))
        sc_plan=read(PLAN/(transfer+'.json'))
        part=local_plan['parts']
        concentration=sum(abs(part[k][0]) for k in h['variables'])/sum(abs(v[0]) for v in part.values())
        put(OUT/'lineage.json',dict(source=SOURCE,target=TARGET_ID,overlap=match,restricted_share=concentration,
            signs_core1=[change['surface'][1]['add_mm3'],local_plan['surface'][1]['add_mm3'],sc_plan['surface'][1]['add_mm3']]))
        lines+=['**部位可复用，方向需重求。** 原件间两个磁芯的对应体素重叠体积约 %.2f 和 %.2f mm³，交叉重叠均为零。037 全变量方案的三块绝对推进贡献占 %.1f%%。019 A、037 全变量和 037 范围迁移在芯 1 上的体积变化依次为 %+.2f、%+.2f 和 %+.2f mm³，芯 2 对应反向补偿。两件全变量方案的材料转移方向相反，限制了具体形状外推。'%(match['mm3'][0,0],match['mm3'][1,1],100*concentration,change['surface'][1]['add_mm3'],local_plan['surface'][1]['add_mm3'],sc_plan['surface'][1]['add_mm3']),'']
        lines+=['|037|D mm/周期|第三段 mm|侧倾均方 rad²|横漂均方 mm²|弱承载|硬验收|','|---|---:|---:|---:|---:|---:|---|']
        for label,t in [('原件',TARGET_ID),('范围迁移',transfer),('本地全变量',local)]:
            r=result(t);v=r['outputs']
            lines+=['|%s|%.5f|%+.5f|%.5g|%.5g|%.5g|%s|'%(label,v[0],phase_stats(t)['quarters'][2],*v[1:],'通过' if r['ok'] else ', '.join(r['issues']))]
        ph=phase_stats(transfer)['quarters']-phase_stats(local)['quarters']
        lines+=['','本地全变量方案预计增益 %+.5f，范围迁移方案预计增益 %+.5f mm/周期。两预测值之差没有超过工程噪声线，独立整步却已拉开差距。范围件保留了全变量首步增益的 %.1f%%，四个相位段相对全变量件的位移差为 '%(local_plan['prediction'][0],sc_plan['prediction'][0],100*item['scope_gain']/(item['scope_gain']-item['scope_minus_local']))+' / '.join('%+.5f'%v for v in ph)+' mm。第三段的少退不足以补回前两段损失。','',
            '风险也发生变化。两种更新都使质心横漂均方上升，受载点横滑累计反而减少。支撑低于 10% 的帧由 3 帧降至 2 帧，最弱支撑却从体重约 8.70% 降到约 5.6%，弱载均方损失反而增大。037 本地件小幅差分中侧倾、弱载均呈负斜率，整步转为增加。目标只反传了 D，不能用这两项局部差分替代风险验收。','']
        verdict={'benefit_only':'有益。没有足够证据说明首步优于本地全变量更新。','benefit_and_first_step_advantage':'有益，并在本例中取得首步优势。','unsupported':'不满足预登记的有益条件。'}[h['validation']]
        lines+=['','**范围迁移%s** 相对原件，推进增益为 %+.5f mm/周期，第三段变化为 %+.5f mm。相对本地件，推进差为 %+.5f mm/周期。'%(verdict,item['scope_gain'],item['q3_change'],item['scope_minus_local']),'',
            '目标原件与 019 同样在第三段出现回退，回退量从 019 的 %.3f 增至 037 的 %.3f mm。037 的侧倾轨迹和旧二维周期特征也不同。两件有共同谱系，器件位置以外的几何和材料也有差异，不能把结果归因于单一换位。'%(abs(q3['quarters'][2]),abs(phase_stats(TARGET_ID)['quarters'][2])),'']
    else:lines+=['目标对照未形成可判定的配对，记作未检验。','']
    from charts import traces
    traces([t for t in tags if not t.endswith('_next')],'019-ABC')
    lines+=['## 首步的四项逐帧曲线','','只画同起点试更，以便辨别侧倾与横漂的差别。第二步拒绝件见主报告。','',
            '![019 首步四项对照](figures/curves019-ABC.png)','']
    follow=SOURCE+'_A_next'
    if follow in tags:
        r=result(follow)
        lines+=['## 反例　能重启和能继续改善须分别检验','',
            '019 A 保存场在独立进程中精确恢复，重新计算的推进导数通过中心差分。第二次试更推进达到 %.4f mm/周期，但净横移 %.3f mm，超过预定 2 mm 上限。末三个周期的横移分别为 %.3f、%.3f、%.3f mm，均同向，且三个周期的受载横滑路程分别为 %.3f、%.3f、%.3f mm，也触发持续侧滑判据。该件拒绝，不作后代的父件。'%(r['outputs'][0],r['total_side'],*r['drift'][1:],*[x[3] for x in r['drag'][1:]]),'',
            '两枚刚件峰值侧倾约 9°，没有翻倒。160 个反力帧中有 25 帧低于体重 10%，其中 13 帧低于 1%。最低载荷接近零，按积分步冲量阈值计的无支撑仍为 0 ms。硬轮廓最小间隙为 −0.039 mm，积分点穿透诊断为零，二者采样对象有别。极弱的平滑接触尾部不能证明真实机器人持续贴地。下一轮应首先在 A 上重新计算横漂和弱承载风险，限制改形幅度，并以 B 复查能否获得更大的稳健余量。','']
    lines+=['## 边界和下轮起点' ,'',
        '迁移结论仅覆盖单一目标的首次更新。未检验跨谱系复用、不同摩擦工况、真实材料、微纹理或多步收敛成本。没有把 019 的具体芯间体积增减方向预设给 037。','',
        '沿用任务书的单一推进目标及硬验收，下轮建议从 '+a+' 与 '+b+' 的真实材料场启动。优先复核计分窗内弱载低谷是否持续，并重算四项导数。保留 019 B 作为横漂较低的同起点对照。']
    write(ROOT/'HYPOTHESES.md','\n'.join(lines)+'\n')
    start=['# 以实际材料场重启','','推荐 '+a+' 和 '+b+'。每件都有 material.npz、manifest.json、physics.json 和独立进程生成的 proof.json。实际外壳与两个芯的材料场按该顺序存放，哈希覆盖小端、连续、64 位浮点数组。','',
        '从实验目录核对并创建网格。','', '~~~powershell','python restart.py --inspect '+a,'python restart.py --inspect '+b,
        'python -c "from restart import initialize; m=initialize(\''+a+'\'); print(m.info())"','~~~','',
        '后续从静止起算，保存全精度状态后再重求 D、侧倾、横漂及弱载梯度。核对哈希无需重新求解。父子关系和硬几何验收见各件清单。rule.json 为已验证状态，hypothesis.json 为看目标导数前的冻结记录。','',
        '[判定和假设](../HYPOTHESES.md) · [复算与恢复](../RUN.md)']
    write(NEXT/'README.md','\n'.join(start)+'\n')
    s=io.StringIO();w=csv.writer(s,lineterminator='\n')
    w.writerow(['id','parent','rms_mm','output','baseline','predicted_change','measured_change','actual','hard_pass','eligible','reason'])
    for t in tags+targets:
        if t in BASE:continue
        p=read(PLAN/(t+'.json'));z=read(OUT/'tests'/(t+'.json'));r=result(t)
        for j,k in enumerate(NAMES):
            w.writerow([t,p['base'],p['rms'],k,result(p['base'])['outputs'][j],z['predicted'][j] if j<len(z['predicted']) else '',
                        z['actual'][j],r['outputs'][j],r['ok'],z['eligible'],','.join(z['reason'])])
    write(OUT/'predictions.csv',s.getvalue())
