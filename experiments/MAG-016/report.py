"""Regenerate the Chinese README using only currently archived observations."""
from evidence import *
NAMES={'shell':'外壳','cores':'双芯','joint':'联合'}
STATES=dict(close='方向和量级接近',direction='方向一致，量级有偏差',magnitude='同号，量级不符',
            opposite='符号相反',low_signal='信号接近误差，未验证',pending='尚未验向',run_failed='正算未完成',stability='稳定性未通过')
PARTS=['外壳','磁芯 1','磁芯 2']
def fmt(x,n=5,plus=False):
    if x is None:return '—'
    return format(x,('+' if plus else '')+'.%df'%n)
def xyz(p):return '('+'，'.join('%.1f'%t for t in p)+')'
def elapsed(t):return fmt(t/60,1) if t else '—'
def layer(p):
    for k in range(3):
        pair=next(group for group in p['pairs'] if k in group['indices'])
        row=pair['arms'][0]
        yield k,row['parts'][str(k)],pair
def where(k,p):
    q=restore('S00')[2]['geometry'];x0,x1=q['lower'][0],q['upper'][0]
    if k:
        pts=load(OUT/'surface'/('part%d.npz'%k))['points']
        x0,x1=min(pts[:,0]),max(pts[:,0])
    side='低 X 端' if p[0]<x0+(x1-x0)/3 else '高 X 端' if p[0]>x1-(x1-x0)/3 else '中段'
    return side+xyz(p)
def short():
    r=audit('d09');v=read(OUT/'diagnostics/d09.json')
    return [
        '## 短程排障',
        '3 ms 质心直接项的标量伴随为 2.440187032046813，独立求导为 2.440187032046794。逐单元换算后，三维标记试验相对误差为 %.2g。'%read(OUT/'diagnostics/d07.json')['relative'],
        '直接将二阶位移弱式切到 BDF 后，60 ms 正向走完，反向在终端求雅可比时触发 log(J) 负值。改用一阶位移与速度、保留原单元辅助变量，54 ms 已从静止走到落地并反算回零，最小 J %.4f，承载峰 %.3f 倍自重。消去辅助变量的支路在 32.25 ms 缩至 0.25 ms，主动停止。'%(r['J_min'],r['peak_support']),
        '54 ms 时，全场导数对已知表扰动的内积为 %.15f，同一次伴随中的标量导数为 %.15f。其差检验导出和基函数变换，不能代替独立的推进量验向。'%(v['scalar_field'],v['scalar_native']),
        '[负对数日志](study/runs/d08.json) · [三维标记](study/diagnostics/d07.json) · [全场交叉检查](study/diagnostics/d09.json) · [着地稳定性](study/checks/d09.json) · [离线链式求导检查](study/preflight.json)'
    ]
def report(phase):
    evidence()
    b=ledger()
    p=read(OUT/'prediction.json') if (OUT/'prediction.json').exists() else None
    end=read(OUT/'end.json') if (OUT/'end.json').exists() else {}
    msg=end.get('reason','')
    results=[compare(pair,p['history']) for pair in p['pairs']] if p else []
    solved=[r for r in results if r['supported']]
    tags=['T8']+([a['name'] for pair in p['pairs'] for a in pair['arms']] if p else [])
    motion=[metrics(i) for i in tags if (AUD/(i+'.json')).exists()]
    if motion:table('motion',motion)
    title='# MAG-016　S00 的局部形状伴随与一次验向'
    intro=[]
    if phase=='front':
        intro+=['**整程伴随计算中，可信度待验。** 目前只确认短程质心导数、材料表的导出及落地稳定性。尚未生成正式改形，尚无独立正算支持材料增减方向。']
    elif not p:
        intro+=['**正式梯度未验证。** 本轮未取得同时满足整程检查和独立验向条件的结果。没有用短算或动力学差分替代正式梯度。']
    else:
        if phase=='prediction':intro.append('**预测已冻结，正算尚未验向。** 以下正向改形是伴随提案，可信度待独立正反试算。')
        else:
            intro.append('**'+ ('独立正算支持'+ '、'.join(NAMES[a['group']] for a in solved)+'方向。' if solved else '暂不能确认伴随梯度可信。')+
                         '** '+ '。'.join(NAMES[r['group']]+'方向'+STATES[r['status']] for r in results)+'。')
        intro.append('正向改形中，'+ '，'.join('%s的最大生长在%s、最大收缩在%s'%(PARTS[k],where(k,s['grow']),where(k,s['shrink'])) for k,s,_ in layer(p))+'。坐标为初始参考系的 (X, Y, Z)，单位 mm。')
        if len(results)==1:intro.append('只检验联合方向，不能拆分外壳和磁芯的贡献。')
        else:intro.append('两对均从 S00 出发。外壳和双芯分别正反验证，未将正向改形叠加做联合正算。')
        for r in results:
            if 'observed' in r:
                intro.append('%s正反差预测 %+.6f，实算 %+.6f mm/周期。正向相对 S00 为 %+.6f，反向为 %+.6f mm/周期。'%(NAMES[r['group']],r['predicted'],r['observed'],r['delta_plus'],r['delta_minus']))
    if msg:intro.append('**收尾记录**　'+str(msg))
    body=[title,*intro,'以净硅胶、磁芯 1、磁芯 2 各自体积不变为前提，初始 PCB、电池和充磁方向固定。所有结论限于该离散模型、步长与已测方向。']
    if p:
        hist=p['history']
        body+=['## 同一视角下的初形、灵敏度和真实改形',
               '![S00 与表面局部灵敏度、正向真实改形](figures/surfaces.png)',
               '灵敏度是标准差 2 mm 的局部法向扰动经体积补偿后的导数，暖色表示局部增厚有利于目标。右列按新旧零面实际距离着色，其他视面的数值见 [表面数据](study/surface)。不同部件的色阶独立。',
               '|部件|位移 RMS (μm)|双向峰值 (μm)|生长与收缩的面积位移加权中心 (mm)|与旧模板余弦|体积差 (mm³)|\n|---|---:|---:|---|---:|---:|\n'+'\n'.join('|%s|%.2f|%.2f|%s → %s|%+.4f|%.2g|'%(PARTS[k],v['rms']*1000,v['peak']*1000,xyz(v['grow_center']),xyz(v['shrink_center']),v['old_cos'],v['volume_error']) for k,v,_ in layer(p)),
               '## 预测、独立正算与耗时',
               'S00 的 BDF 基线为 %.7f mm/周期。独立 4T 终点与 8T 路径在 4T 的 X 差折算到 D 为 %.3g mm/周期。'%(hist['baseline_D'],hist['repeat_D_error']),
               '预测使用修复后真实控制量差。表投影改用重建材料表的正反差与同一伴随表梯度相乘。正反差单位均为 mm/周期，耗时含编译，配对墙钟取并行区间的并集。']
        lines=['|对象|控制量预测|表投影|D+|D−|实算正反差|实算 / 预测|误差参考|墙钟 min|结论|','|---|---:|---:|---:|---:|---:|---:|---:|---:|---|']
        for tag in ['T4','T8']:
            lines.append('|%s 终端伴随|—|—|—|—|—|—|—|%s|从静止算起|'%(tag,elapsed(duration(tag))))
        for pair,r in zip(p['pairs'],results):
            r['seconds']=pair_time(pair)
            lines.append('|'+ '|'.join([NAMES[r['group']],fmt(r['predicted'],6,True),fmt(r['projected'],6,True),fmt(r.get('Dplus'),6),fmt(r.get('Dminus'),6),fmt(r.get('observed'),6,True),fmt(r.get('ratio'),3),fmt(r.get('floor'),6),elapsed(r['seconds']),STATES[r['status']]])+'|')
        table('outcomes',results)
        body+=['\n'.join(lines),
               '误差参考取 0.003 mm/周期经验下限、两倍中心不对称量、五倍 4T 重复偏差、两倍表投影差与纳米输出量化参考的最大值。它包含曲率和修复影响，不能当作置信区间或网格收敛界。详见 [分项](study/outcomes.csv)。',
               '[先验预测](study/prediction.json) · [预测 SHA-256](study/prediction.sha256.md) · [修复后隐式场](study/design) · [终端表梯度](study/adjoint) · [三张曲面的节点梯度](study/gradient.npz) · [实际表面度量](study/metric.json)']
        if end.get('prediction_sha'):
            body.append('独立正算使用[冻结预测提交](https://github.com/zheng1524/comsol/commit/'+end['prediction_sha']+')中的形状和材料表。')
    if motion:
        body+=['## 运动和承载',
               '![质心、承载、横漂和侧倾](figures/motion.png)',
               '|算例|D (mm/周期)|4 个周期的净推进 (mm)|承载 / 自重均值|材料坐标承载中心 X (mm)|净横漂 (mm)|侧倾峰 (°)|最小 J|检查|\n|---|---:|---|---:|---:|---:|---:|---:|---|\n'+'\n'.join('|%s|%.6f|%s|%.4f|%.2f|%+.4f|%.3f|%.4f|%s|'%(r['run'],r['D'],' · '.join('%.3f'%x for x in r['cycles']),r['mean_support'],r['load_x_reference_mm'],r['Znet_mm'],r['roll_deg'],r['min_J'],'通过' if r['valid'] else ', '.join(r['failed'])) for r in motion)]
        if motion[0]['run']=='T8':
            old=read(ROOT.parent/'MAG-015'/'study/checks/baseline.json')
            first=motion[0]
            body+=['S00 上轮广义 α 的 D 为 %.6f，本轮 BDF 的差为 %+.6f mm/周期。承载均值由 %.4f 变为 %.4f 倍自重，侧倾峰由 %.3f° 变为 %.3f°。本轮仅在 BDF 内配对。'%(old['values'][0],first['D']-old['values'][0],old['mean_support'],first['mean_support'],old['roll_deg'],first['roll_deg'])]
        for r in results:
            if 'observed' not in r:continue
            u,v=metrics(r['plus']),metrics(r['minus'])
            ph=np.subtract(u['mean_phases'],v['mean_phases']);j=int(np.argmax(abs(ph)))
            body.append('%s正向相对反向，四个四分之一周期的平均前进差依次为 %s mm。差值绝对值最大的是第 %d 段。承载中心的参考 X 改变 %+.3f mm，周期内回退量改变 %+.4f mm，净横漂改变 %+.4f mm。这些是同时观测到的变化，不能单独确定因果。'%(NAMES[r['group']],'、'.join('%+.4f'%u for u in ph),j+1,u['load_x_reference_mm']-v['load_x_reference_mm'],u['backtrack_mm_per_cycle']-v['backtrack_mm_per_cycle'],u['Znet_mm']-v['Znet_mm']))
        body+=['[逐项检查](study/checks) · [运动数据](study/tracks) · [运动汇总](study/motion.csv)']
    if any(e.get("archive_repair") for e in b["items"]):
        body.append('归档说明　早期计时器的局部变量重名导致终端批处理成功退出后被误标为失败。按退出码 0、原始输入 SHA-256、完整前后步数和导出标志重读同一批输出，保存原墙钟区间。未重算或更改轨迹。')
    body+=short()+['## 复核范围',
        '隐式面网格 0.5 mm。动力学参考网格为 32 × 6 × 8，实际保留 1011 个 Q1 六面体，1429 个节点。每单元 6 × 8 × 6 子采样，8 个积分点，4 个 Y 向接触切片。1 ms 时间步，3 ms 输出。空间网格收敛、时间步收敛、连续全场梯度和实验实物性能均未验证。',
        '计时从 '+b['start']+' 开始，调试和重试计入 5 h 最长连续墙钟，最多两路并行。'+('最后一次求解结束时累计 %.1f min。'%((max(x['epoch']+x.get('seconds',0) for x in b['items'])-b['epoch'])/60) if phase=='final' else '此版本为阶段记录。'),
        '[任务书](TASK_MAG_016.md) · [方法、设置与复现命令](METHOD.md) · [全部运行及耗时](study/runs.csv) · [预算](study/budget.json) · [求解器记录](study/solver.csv) · [时间步](study/timesteps.csv) · [运行详情](study/runs)']
    put(OUT/'summary.json',dict(phase=phase,reason=msg,results=results,motion=motion))
    write(ROOT/'README.md','\n\n'.join(body)+'\n')
if __name__=='__main__':report(sys.argv[1])
