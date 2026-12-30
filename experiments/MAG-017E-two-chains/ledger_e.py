"""Rebuild the human and machine readable trial ledger from frozen plans and decisions."""
from paths_e import *
def metric(n):return load_json(S/'metrics'/(n+'.json'))
def decision(n):
    p=S/'decisions'/(n+'.json')
    if p.is_file():return load_json(p)
    return {}
def fmt(x,form='.5f'):
    if x is None:return '—'
    return format(x,form)
def triple(r,k):return ' / '.join(fmt(x[k]) for x in r['changes'])
def stage(r):
    n=r['name'];op=r['role'];a=r['analysis']
    if op=='trial':
        d=decision(n)
        if not d:return '待审查'
        if not d['accepted']:return '拒绝，'+', '.join(d['issues'])
        return '接受' + {'repair':'修复','advance':'推进','prevention':'预防'}[d['purpose']]
    if op=='probe':
        k=a['axis']
        return '联合测斜率' if k=='joint' else ['外壳','芯 1','芯 2','角 1','角 2'][k]+'试探'
    if op=='cross':return '交叉 F'+a['corner']
    if op=='repeat':return '同条件重复'
    if op=='check':return '联合半步检验'
    if op=='advance_control':return '只取推进方向对照'
    return op
def tables():
    plans=sorted((load_json(p) for p in (S/'plans').glob('*.json')),key=lambda r:r['time_epoch'])
    completed=[];trial=[];other=[];geometry=[];geocsv=[];daily=[];motion=[];live=[];stability=[];prevention=[];reservation=0
    total=0.
    for p in plans:
        n=p['name']
        if not (JOBS/n/'reserved.json').is_file():continue
        reservation+=1
        if not (S/'children'/n/'audit.json').exists() or not (S/'metrics'/(n+'.json')).exists():
            live.append(n);continue
        a=metric(p['parent']);b=metric(n);d=decision(n);q=p['analysis'];op=p['role']
        elapsed=load_json(S/'children'/n/'audit.json')['timing']
        total+=elapsed['total_s']
        cl='合格' if b['eligible'] else '、'.join(b['failed'])
        delta=b['S6_mm']-a['S6_mm'];name=f"[{n}](study/children/{n}/audit.json)"
        resp=f"[{stage(p)}](study/decisions/{n}.json)" if d else stage(p)
        line=f"|{reservation}|{name}|{p['parent']}|{resp}|{b['S6_mm']:+.6f}|{delta:+.6f}|{cl}|{elapsed['total_s']/60:.1f}|"
        daily.append(line)
        row=dict(order=reservation,name=n,chain=p['chain'],role=op,parent=p['parent'],result=stage(p),
            radius=p['radius'],actual_radius=p['actual_radius'],next_radius=d.get('next_radius'),
            S6_mm=b['S6_mm'],v_mm_s=b['S6_mm']/.9,delta_S6_mm=delta,delta_D_mm=delta/6.,
            heldout_prediction=q.get('prediction') if op in ('trial','check') else None,
            assessed_gain=d.get('observed'),rho=d.get('rho'),epsilon=q.get('eps'),units=q.get('units'),
            predicted_delta_D=q.get('predicted_delta_D'),predicted_S6_mm=q.get('predicted_S6'),
            map_error=q.get('map_error'),repeat_error=q.get('repeat_error'),eps_D=q.get('epsilon_D'),
            risk_predicted=q.get('prevent_drop'),risk_observed=d.get('prevent_measured'),prevent_rho=d.get('prevent_rho'),
            peak_bw=b['peak_bw'],peak_ms=b['peak_ms'],rise_bw=b['rise_bw'],rise_ms=b['rise_end_ms'],
            roll_signed_deg=b['roll_signed'],roll_ms=b['roll_at'],side_mm=b['side_mm'],eligible=b['eligible'],
            flags=b['failed'],accept=d.get('accepted'),issues=d.get('issues'),angle_changes_deg=p['angle_change_deg'],
            log_sha=b['log_sha'],key=b['key'],created=p['created'],**{k:elapsed[k] for k in ['start','finished','total_s','batch_s','solve_s','compile_s','peak_mib']})
        completed.append(row)
        if op=='check':
            l=load_json(S/'lineage'/('P_G0.json' if p['chain']=='P' and (S/'lineage/P_G0.json').exists() else p['chain']+'.json'))
            ch=l['check'];assert ch['name']==n
            row.update(assessed_gain=ch['observed'],rho=ch['ratio'])
        if op in ('check','trial'):
            dd=q.get('predicted_delta_D')
            fromstate=f"[{n}](study/plans/{n}.json)"
            trial.append(f"|{fromstate}|{q['mode']}|{p['radius']:.2f} / {p['actual_radius']:.3f}|{q['prediction']:.7f}|{fmt(row['assessed_gain'],'.7f')}|{fmt(row['rho'],'.4f')}|{q['eps']:.7f}|{fmt(dd,'+.6f')} / {delta/6:+.6f}|{fmt(d.get('next_radius'),'.2f')}|")
            if 'prevent_drop' in q:
                drop=a['soft']['impact_peak']-b['soft']['impact_peak']
                prevention.append(f"|{n}|{q['prevent_drop']:.7f}|{drop:.7f}|{drop/q['prevent_drop']:.4f}|{q['prevent_error']:.7f}|{a['peak_bw']-b['peak_bw']:+.6f}|{delta:+.6f}|")
        for j,item in enumerate(p['changes']):
            geocsv.append(dict(parent=p['parent'],name=n,part=['shell','core1','core2'][j],**item))
        da,db=p['angle_change_deg']
        geometry.append(f"|[{n}](study/plans/{n}.json)|{triple(p,'rms')}|{triple(p,'peak')}|{triple(p,'added')}|{da:+.5f} / {db:+.5f}|")
    for f in ['P_G0','P','S']:
        path=S/'lineage'/(f+'.json')
        if not path.exists():continue
        line=load_json(path)
        names=[line['root']]+[n for n in line['history'] if n not in line['skip'] and load_json(S/'plans'/(n+'.json'))['role'] not in ('repeat','probe') or (n[0]=='H' and n not in line['skip'])]
        for n in names:
            b=metric(n);dx=' / '.join(f"{z:+.4f}" for z in b['dx'])
            motion.append(f"|[{n}](study/traces/{n}.csv)|{dx}|{sum(b['back'])+b['S6_mm']:.5f}|{sum(b['back']):.5f}|{b['S6_mm']/.9:+.5f}|")
            if f=='S':
                d=np.genfromtxt(S/'traces'/(n+'.csv'),delimiter=',',names=True)
                cp=d['cop_ref_mm'][b['peak_ms']]
                stability.append(f"|[{n}](study/metrics/{n}.json)|{b['roll_signed']:+.5f} @ {b['roll_at']}|{b['over_tilt_ms']}|{b['side_mm']:.5f}|{b['peak_bw']:.6f} @ {b['peak_ms']}|{cp:.2f}|{b['rise_bw']:.5f} @ {b['rise_start_ms']}–{b['rise_end_ms']}|{b['zero_n']} / {b['longest_weak_ms']}|{b['S6_mm']:+.6f}|")
    csv_file(S/'decisions.csv',completed);csv_file(S/'geometry.csv',geocsv)
    pending='，尚未完成 '+', '.join(live) if live else ''
    budget=load_json(S/'budget.json')
    mins=[r['total_s']/60 for r in completed]
    def block(title,cap,columns,items):
        return '\n\n## '+title+'\n\n'+cap+'\n\n|'+columns+'|\n|'+'---|'*(columns.count('|')+1)+'\n'+'\n'.join(items)
    body=f"""# 双链逐次台账

017E 更新使用 {reservation} / {budget['max_launches']} 次启动，完成审计 {len(completed)} 次{pending}。含编译和本机验收各次合计 {total/3600:.2f} 小时，单次 {min(mins):.1f}–{max(mins):.1f} 分钟。筛查、独立多保真试点和独立平移试算分开记账。[完整数值与时刻](study/decisions.csv) · [独立复算](study/verification.csv) · [所有面变化](study/geometry.csv) · [事前改道](study/redirect.json)"""
    body+=block('按登记顺序列出所有正算','进展以自己的亲本为基准。同条件重复、独立验证、斜率测量与对照均不进入接受步数。net 表示推进未达标。','序|算例|亲本|用途或决定|S₆ mm|相对亲本 mm|资格或失败项|分钟',daily)
    body+=block('事前预测与事后验证','repair 的预测和实测是同一无量纲严重度的下降，advance 的单位是 mm/圈。ΔD 永远为 mm/圈。半步用于检验方向，不更新亲本。链接是子代发算前保存的预测与误差构成。','设计|模式|半径 / 实际|预测|实测|ρ|门槛|预测 / 实测 ΔD|下一半径',trial)
    if prevention:
        body+=block('稳定链的额外要求','按归一化平滑峰值降幅核对，后两列给未平滑的峰值变化和推进差。半步不计接受。','算例|预计下降|实测下降|比值|门槛|原始峰值下降 / 自重|ΔS₆ mm',prevention)
    body+=block('首圈到末圈','前行、回退是 900 个逐毫秒差值分正负后各自累计的非负行程。两者之差为 S₆。速度保留方向。','记录|第 1 到第 6 圈净位移 mm|前行 mm|回退 mm|速度 mm/s',motion)
    body+=block('S 的风险是否转移','侧倾取全程绝对值最大时的原符号。横漂取两个基准的最坏值。峰值和增载取驱动段，时刻为绝对 ms。承重位置取峰值帧的材料参考 X。','记录|有符号侧倾 ° @ ms|越线 ms|横漂 mm|峰值 / 自重 @ ms|承重 X mm|增载 / 自重 @ ms|失载帧 / 最长弱承载 ms|S₆ mm',stability)
    body+=block('实际改形和充磁变化','相对登记亲本。每组三个值依次为外壳、芯 1、芯 2。每块新增与收缩等体积。位移为面法向变化。实际生长与收缩中心、极值位置和两角均保存在逐案链接中。','设计|RMS mm|局部最大 mm|各块新增 mm³|角度变化 °',geometry)
    write_text(E/'CHAINS.md',body+'\n')
    print('entries',len(completed),'trials+checks',len(trial),'pending',live)
if __name__=='__main__':tables()
