"""Chinese evidence index generated only after offline verification."""
from analyze import *
def report(full):
    v=read(OUT/'verified.json')
    assert v['passed'] and v['stage']==('final' if full else 'front')
    a=read_table('candidates');b=ledger()
    elapsed=(datetime.datetime.fromisoformat(b['timestamp'])-datetime.datetime.fromisoformat(b['start'])).total_seconds()
    def sec(k):return sum(u.get('seconds',0.) for u in b['items'] if u['kind']==k)
    stage='完成，未启动下一轮' if full else '前台复核完成，剩余计算及终验待执行'
    roots=len(set(u['root'] for u in a))
    valid=sum(u['geometry']=='ok' for u in a)
    eligible=sum(u['eligible']=='True' for u in a)
    txt=f"""# MAG-012 · {stage}

{v['proposals']} / 120 个计划内提案，{roots} 个独立根。二维正式单地 {b['P']} / 768，另有 {b['test2']} 次短检。三维 {b['F']:.6f} F + {b['R']:.4f} R，距上限尚余 {30-b['F']:.6f} F + {6-b['R']:.4f} R。余量不自动使用。

从预检到账本最近更新用时 {elapsed/60:.1f} 分钟，含开发、等待和核验。任务累计秒数含编译，双线程有重叠。二维正式 {sec('P'):.1f}，短检 {sec('test2'):.1f}，三维正算 {sec('F'):.1f}，反传 {sec('R'):.1f}。[账本](study/budget.json) · [进度和档案](study/progress.json) · [核验](study/verified.json) · [复核与恢复](METHOD.md)

已核验 {v['motions']} 个有轨迹的工况，计分段闭合 {v['closed_cycles']} 个周期，另有 {v['incomplete']} 条中断记录。发布分支为 experiment/mag-012-morphology。远端提交号由发布程序在推送后校验。
"""
    write(ROOT/'STATUS.md',txt)
    additional='双向倾斜和后台跨根检查尚未执行。以下结果限于前台。'
    if full:
        add=read(OUT/'additional.json')
        additional='| 三维复核 | 高摩擦 | 低摩擦 | 双地判定 |\n|---|---:|---:|---|\n'
        for t in [add['child'],add['root']]:
            rows=[result3(t,g) for g in 'HL']
            vals=['中断' if q['D'] is None else f"{q['D']:+.3f}" for q in rows]
            verdict='通过' if all(q['usable'] for q in rows) else '未通过，见工况表'
            additional+=f"| {t} | {vals[0]} | {vals[1]} | {verdict} |\n"
        additional+='\n[补充名单](study/additional.json)依据完整性、侧翻、黏结和最长离地选择另一个独立根。另复核前台双芯家系的直接子代，三维检查不回填二维档案。\n\n'
        additional+='| 初始倾角 | 地面 | 步长 mm/周期 | 4T → 8T 板侧倾 ° | 计分横漂 mm | 判定 |\n|---:|---:|---:|---:|---:|---|\n'
        for deg in [-2,0,2]:
            for g in 'HL':
                r=result3('3163_019',g,deg)
                if r['D'] is None:additional+=f"|{deg}|{g}|中断|—|—|失效|\n";continue
                roll=r['roll_by_T']
                additional+=f"|{deg:+}|{S['mu'][g]}|{r['D']:+.3f}|{roll[4][1]:+.2f} → {roll[8][1]:+.2f}|{r['drift'][2]:+.3f}|{'通过' if r['usable'] else '未通过'}|\n"
        additional+='\n![微倾](figures/tilt.png)\n\n[逐周期侧倾与横漂](study/tilt.csv)保留全程和两个刚件的峰值。扰动仅限亲代，不能外推给试更件。'
    breakdown=''
    for seed in S['seeds']:
        group=[q for q in a if int(q['seed'])==seed]
        breakdown+=f"|{seed}|{len(group)}|{len(set(q['root'] for q in group))}|{sum(q['geometry']=='ok' for q in group)}|{sum(q['numeric']=='True' for q in group)}|{sum(q['kept']=='True' for q in group)}|\n"
    msg=f"""# MAG-012　同一制造约束下的构型与运动

**{stage}。** 一条双芯谱系在两地稳定前进，同起点联合扰动把较差地面步长从 **2.174 提高到 2.293 mm/周期**。另一条单芯谱系在两地翻倒。这组仿真支持构型和运动有差异，尚不能将差异归因于芯数。

![侧剖、俯视与读数](figures/overview.png)

![每列一类地面，每行一条独立谱系](figures/nominal.gif)

动画从 2T 开始，地面固定。下排触发验收边界时定格。上排的 4T–8T 才用于计分，动画中的累计位移以 2T 为零。以下均为自研模型结果。材料、封装和走线未经实物标定。[状态与成本](STATUS.md) · [方法和复算](METHOD.md) · [全部工况](study/motion.csv)

## 一　构型能分化，档案证据有限

首批 96 个独立起点有 17 件几何合格，6 单芯、11 双芯，未得到合格三芯。按外形质心平移对齐后，外壳 1−Dice 中位数 0.232，四分位数 0.197 和 0.279，最近邻中位数 0.154。磁材并集相应为 0.678、0.581、0.817 和 0.466。磁材分布的差别大于外轮廓。该量同时反映芯的位置和形状。[距离数据](study/diversity.json) · [尺寸、角度与器件](study/geometry.csv)

11 件双芯中 10 件沿 X 投影互不相交，前后排列仍占主导。3163_019 的两芯沿 X 重叠 3.51 mm，中心高度相差 4.65 mm，较厚芯高约 10.94 mm，另一芯高 5.04 mm。单芯 3109_015 的电池与板则沿 X 重叠 4.56 mm。二维投影重叠并不表示实体碰撞。

![全部初始几何可行件与档案](figures/atlas.png)

| 种子 | 提案 | 独立根 | 几何可行 | 二维双地数值有效 | 入档次数 |
|---|---:|---:|---:|---:|---:|
{breakdown}
共 {len(a)} 次提案，{valid} 件几何过关，二维双地可持续 {eligible} 件。首批高摩擦只有一个数值有效件，2×2 中位分界退化，无法比较格间覆盖。按 005 的空档回退仅做一批诊断，不把失效样本当作精英。[提案和淘汰](study/candidates.csv) · [几何失败](study/rejections.csv) · [选择时的池与理由](study/selection.json) · [入档历史](study/progress.json)

## 二　真实更新与运动分化

三维高摩擦下，双芯亲代的支撑中心迁移为体长的 0.774，承载分散为 0.104。单芯为 0.833 和 0.039，支撑更集中，最长连续离地 28.32 ms。后者在低摩擦 5.70T 翻倒，高摩擦 6.10T 先达到穿透线，两地全程最大穿透为 0.444 和 0.508 mm。失效后的有符号读数仅用于诊断。二维对双芯亲代低摩擦的行列式判为失效，三维独立运行通过，体现筛选误差。

![外层更新与等比例增减材](figures/changes.png)

- [3163_019 → 3163_033](figures/3163_019.gif) 的两芯从 2001 / 799 变成 2169 / 631 mm³。磁角从 44.20° / −152.41° 变成 40.63° / −148.84°。体长仅增 0.38 mm，扣除平移、转动和等比缩放后两芯表面残差仍约 0.27 / 0.26 mm。正侧 032 在细颈检查淘汰。负侧 033 在二维的较小位移为 4.414，但行列式与重复性失败。
- [3109_015 → 3109_032](figures/3109_015.gif) 的芯量保持 2800 mm³，磁角从 23.87° 变为 20.30°，芯的拟合形状残差约 0.23 mm。两地仍后退，伴有穿透。两条外层更新均拒绝，不从失效值算增益。[实体增减与改形](study/material.csv) · [父子判定](study/follow.json)

## 三　同一有效三维亲代的对照

| 方案 | 实际表面 RMS mm | 一阶预测 | 高摩擦 | 低摩擦 | 实际 ΔJ | 判定 |
|---|---:|---:|---:|---:|---:|---|
| 双芯亲代 | — | — | 2.174 | 3.196 | — | 名义通过 |
| [联合扰动](figures/3163_019_joint.gif) | 0.0219 | +0.124 | 2.293 | 3.548 | +0.119 | 接受 |
| [梯度试更](figures/3163_019_gradient.gif) | 0.0222 | +0.575 | 2.951 | 4.055 | +0.777 | 拒绝 |

位移单位为 mm/周期。梯度试更在低摩擦下每周期依次前进 4.499、4.780、3.977、2.966 mm，重复误差从 0.442 增至 2.296 mm，板侧倾峰值升至 9.05°。平均速度掩盖了后两周期减速。亲代重复误差本身也靠近 0.45 mm 上限。仅比较了这一个起点，微小收益尚无跨网格确认。

两种试更固定器件和磁角，共用样条控制和稳定接触区。外层候选还改变了器件和角度，故局部使用一次同尺度联合扰动。梯度方向来自较差的高摩擦地面。分块一阶预测中，接触面 +0.353，两芯 +0.092 和 +0.117，纵剖和宽度合计 +0.013。它们是局部线性化，不能作部件因果解释。中心差分与反传相对误差 6.90×10⁻⁷，有 6 / 10 个节点时刻切换接触。联合试更花费 2F，梯度试更 2F + 1R，方向核对另计 2F，亲代共用 2F。[试更与分块](study/plans/3163_019_accept.json) · [差分核对](study/plans/3163_019_fd.json) · [全部账本](study/budget.json)

## 四　推进来自哪一段

![逐周期、分段与回退](figures/cycles.png)

联合扰动在高摩擦下每周期多推进 0.0815 mm、少回退 0.0380 mm。四段净变化依次为 +0.017、+0.047、+0.073、−0.018 mm。180°–270° 原本净退 0.181 mm，更新后净退 0.109 mm。低摩擦同一段由前进 0.795 增至 0.941 mm，第四段也多进 0.111 mm。两地在这段方向相同，运动细节不同。低摩擦的零回退只限每周期 40 间隔采样。[逐周期表](study/quarters.csv) · [差值闭合](study/differences.csv)

![曲率和承载份额](figures/support.png)

高摩擦亲代的 4 / 13 站点给出 C = 0.0685、S = 2.1066、E = −0.0013 mm/周期。长度和承载基频解释率为 63.2% 与 51.1%，相位差约 137.5°，C₁ = 0.1144 mm，高于实际 C。换到 5 / 12 站点，相位差约 143.8°，C 变为 0.0506。低摩擦主测点的长度解释率只有 43.4%。高摩擦联合扰动的 C 降至 0.0633，S 增至 2.2301。S 包含内部形变，不能当作耗散。梯度件低摩擦有弱承载帧，留空。[两对测点](study/waves.csv)

**波动证据不足。** 目前没有两个独立起点的有效改善，也没有证明相邻多段存在稳定相位传播。两点相位和局部第三段变化不足以设置下一轮目标。建议保留双地目标与现有搜索，优先在另一独立根和加密网格验证第三段变化及侧倾，不自动开启下一轮。

## 五　补充检查与范围

{additional}

名义复核、微倾和方向差分分开计数。没有执行 COMSOL、硬件试验或额外优化轮次。输入、适用范围和限制见[任务书](brief/TASK_MAG_012.md)与[方法说明](METHOD.md)。
"""
    write(ROOT/'README.md',msg)
if __name__=='__main__':report(read(OUT/'verified.json')['stage']=='final')
