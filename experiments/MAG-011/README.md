# MAG-011　随机初形与物理梯度驱动的多材料演化

**已完成**　当前合格构型 [K3_033_r2b](study/designs/K3_033_r2b.json) 的 J 为 **+5.1632 mm/周期**。相对独立合格基准，净增量为 +0.8336 mm/周期。 [进度与复算](STATUS.md) · [逐项验收](study/updates.csv) · [方法](METHOD.md)

192 件中 117 件通过几何检查。12 件中 8 件通过 4T，但续到 8T 后没有一件合格。两件首步试件中只有三芯件独立通过，取得 +4.3296 mm/周期。它的原件翻倒，不能把前后差额算作可信改善。首次开放二维接触面的整步也因翻倒与黏结错位被拒。无待算主线。

![各组初筛代表、诊断首步和真实轮廓](study/figures/comparison.png)

![三芯实际试件在同一地面上的同步运动](study/figures/final_fixed.gif)

[随质心视图](study/figures/final_follow.gif) · [初形与双芯、三芯试件同相位复算](study/figures/fixed.gif) · [对应随动视图](study/figures/follow.gif)。金点是含舱质心，红点是压力中心。侧剖随三维运动投影，侧翻时可显著变窄。ΔX 从各自 4T 起算，坐标和运动等比。

## 1　同样的胶和磁材，能长出多少不同形状

主种子 11011，每组 64 件，无补样。保持纯胶 10400 mm³、磁材 2800 mm³、舱重 1302 mg。可行件长 91.07–98.74 mm，高 11.04–16.37 mm，宽 16.39–20.12 mm。硬体积最大绝对误差为纯胶 0.137 mm³ 以内、磁芯合计 0.0031 mm³ 以内。最小采样间距 1.142 mm。几何通过仍需实物验证。

![单芯全部可行件](study/figures/all1.png)
![双芯全部可行件](study/figures/all2.png)
![三芯全部可行件](study/figures/all3.png)

| 芯数 | 通过 | 外形距离 Q1 / 中位 / Q3 | 芯布局距离 Q1 / 中位 / Q3 | 最近邻中位数，外形 / 芯 |
|---|---|---|---|---|
| 1 | 50/64 | 0.226 / 0.259 / 0.298 | 0.330 / 0.602 / 0.937 | 0.163 / 0.156 |
| 2 | 42/64 | 0.202 / 0.230 / 0.264 | 0.492 / 0.622 / 0.736 | 0.157 / 0.292 |
| 3 | 25/64 | 0.213 / 0.239 / 0.275 | 0.548 / 0.633 / 0.703 | 0.174 / 0.375 |

三组无重复。芯布局距离中位数均高于外形距离。三芯组最常见的淘汰原因为预埋件未完全包住，共 17 件，其次为预埋件或窗口相交，共 14 件。不同组的可行率也受生成规则影响。[全部尝试](study/attempts.csv) · [各件种子及判据](study/seeds/) · [最近邻与实际中心](study/nearest.csv) · [距离统计及充磁角](study/selection.json)

![制造筛选与拒绝实例](study/figures/rejections.png)
![两类距离矩阵及分布](study/figures/diversity.png)
![厚度、宽度与各芯位置](study/figures/profiles.png)

## 2　同尺度的 12 件和初筛

每组先选几何中位，再贪心取三件最远样本。各芯充磁方向、舱位在轨迹内固定。3T–4T 只比较变形和承载响应。以形变 RMS 和压力中心相对质心迁移的平均名次选出 K1_038、K2_017、K3_033。

![十二件与各芯充磁方向](study/figures/gallery.png)
![纠偏后十二件同步短动画](study/figures/screen.gif)
![穿透、变形、滑移和排名](study/figures/screen.png)

原法向罚刚度 52 的同批 [短动画](study/figures/first_screen.gif) 和 [计算记录](study/original/) 单独保存。将罚刚度统一调整到 416 并隐式处理法向阻尼后，同一批从静止重算。4T 通过件从 3 增至 8，只能说明数值设置的影响。12 件主网格的弥散纯胶误差范围为 −55.21 至 +11.45 mm³，磁芯为 +26.92 至 +55.16 mm³，含舱质量 17.727–17.769 g。硬实体守恒不能消除弥散误差。[两次初筛](study/screen.csv)

![首选几何、舱位、尺寸与体积](study/figures/starts.png)
![八件资格检查与失效时间](study/figures/timeline.png)

两件在 4.6356T、4.5458T 触发积分保护，另六件都出现舱轴倒向。K3_021 尽管测得 +0.8695，仍有 0.2913 mm 占据点穿透且舱轴最低为 −0.224。不得据此推选最佳芯数。[8T 资格表](study/qualification.csv) · [六件完整运动](study/figures/baselines.gif) · [曲率与法向载荷](study/figures/baseline_space.png)

## 3　从预测到实算

每行是一次实际试更或对照。J、预测和差值单位均为 mm/周期。差值与比值只在有可比基准时显示。末尾 b 为同一轮缩半。原始控制梯度、投影、分块预测与真实补偿分别保存在 [计划](study/plans/) 中。各块是线性预测，独立正算见 [运行档案](study/runs/)。

| 试件 | 起点 | 预测 | 复算 J | 有效差值 | 实际/预测 | 判定 | 图 |
|---|---|---:|---:|---:|---:|---|---|
| [K2_017_body](study/decisions/K2_017_body.json) | K2_017 | +2738.8675 | -10.2684 | — | — | 形变、穿透、翻倒、黏结，不接受 | [材料](study/figures/K2_017_body_changes.png) |
| [K2_017_cores](study/decisions/K2_017_cores.json) | K2_017 | +1584.4547 | -15.9200 | — | — | 形变、穿透、翻倒、黏结，不接受 | [材料](study/figures/K2_017_cores_changes.png) |
| [K2_017_diag](study/decisions/K2_017_diag.json) | K2_017 | +4323.3222 | -10.3164 | — | — | 形变、穿透、翻倒、黏结，不接受 | [材料](study/figures/K2_017_diag_changes.png) |
| [K3_033_diag](study/decisions/K3_033_diag.json) | K3_033 | +972.6077 | +4.3296 | — | — | 合格，另立基准 | [材料](study/figures/K3_033_diag_changes.png) |
| [K3_033_r2](study/decisions/K3_033_r2.json) | K3_033_diag | +32.0532 | -3.9454 | — | — | 翻倒、黏结，不接受 | [材料](study/figures/K3_033_r2_changes.png) [接触](study/figures/K3_033_r2_patch.png) |
| [K3_033_r2b](study/decisions/K3_033_r2b.json) | K3_033_diag | +16.8738 | +5.1632 | +0.8336 | +0.049 | 接受 | [材料](study/figures/K3_033_r2b_changes.png) [接触](study/figures/K3_033_r2b_patch.png) |
| [K3_033_r3](study/decisions/K3_033_r3.json) | K3_033_r2b | +257.2768 | +2.0886 | — | — | 穿透、翻倒、黏结，不接受 | [材料](study/figures/K3_033_r3_changes.png) [接触](study/figures/K3_033_r3_patch.png) |
| [K3_033_r3b](study/decisions/K3_033_r3b.json) | K3_033_r2b | +129.9773 | +2.6645 | — | — | 翻倒、黏结，不接受 | [材料](study/figures/K3_033_r3b_changes.png) [接触](study/figures/K3_033_r3b_patch.png) |

![三芯轨迹每次实际设计及等比叠图](study/figures/history_final.png)

[边界 RMS、P95、峰值、上下侧份额、体积、逐芯质心移动和形状残差](study/displacement.csv) · [全部设计](study/designs/) · [伴随重放](study/gradients/)

**三芯首步。** 身体原建议经投影后实际峰值 1.008 mm，因超过 0.65 mm 改用 65% 尺度，外面降至 0.451 mm。芯 1、2、3 的体积变化约为 −63.03、+69.24、−6.21 mm³。扣除刚体运动和等比缩放后，三芯仍分别有 0.0547、0.0537、0.0229 mm 形状残差。原件在 6.325T 倒向。试件从静止复算，舱轴最低 0.950，占据点穿透 0.181 mm，硬面采样 0.187 mm，黏结错位 0.405 mm。它由此成为[独立基准](study/restart.json)，不追认与原件的差值。

![三芯首步材料增减](study/figures/K3_033_diag_changes.png)

**首个局部更新。** 合格基准有 30 个小片在末两周期都承载 ≥0.5%，分别覆盖 81.40%、80.71% 的冲量。局部项的[完整双侧差分](study/direction_local.json)为 26.2730，反传为 26.2683，相对误差 0.018%。加上纵剖、宽度、各芯和分模、体积补偿后，[整步预测](study/plans/K3_033_r2.json)为 +32.0532。独立[复算](study/runs/K3_033_r2.json)由 +4.3296 降至 −3.9454，最后一周期后退 19.4893，舱轴倒向且黏结错位 1.195 mm。该步被拒。微小扰动下的导数吻合，跨越翻滚和承载切换的有限变化仍明显失准。

![承载与首个二维增量](study/figures/K3_033_r2_patch.png)
![首个局部更新的几何与真实转移量](study/figures/K3_033_r2_changes.png)

## 4　运动、成本和局限

K3_033_r2b 的四个计分周期依次为 +4.8115、+5.4100、+5.0929、+5.3385 mm。每周期平均前进 5.16771 mm、回退 0.00450 mm，差为 +5.16321 mm。合格基准对应前进 4.40833、回退 0.07876。下图白色是支承低于自重 1% 的时段，未据此推断行波或相位领先。[逐周期核账](study/cycles.csv) · [轻量轨迹](study/tracks/) · [首步两组时空图](study/figures/trial_space.png)

![每次试件的曲率变化与法向承载](study/figures/history_final_space.png)

[双芯独立复算](study/split.json) 沿用联合试件的控制分块，分别重新做体积补偿。只改身体与只改磁芯的 J 分别为 -10.2684、-15.9200。原件失效，不能据此分摊可信增益。未做加密对照，网格收敛性未知。 计入短检、失败和纠偏，共 **29.560225 F / 30 F，4.3500 R / 10 R**。[统一账本](study/budget.json) · [方向抽查](study/direction.json) · [离线核验](verify.py) · [任务书](TASK_MAG_011_RANDOM_IMPLICIT_GROWTH.md)

仅使用自研三维仿真器和均匀旋转场。没有扫描参数或调角度。电池仅建模弱感应转矩，未标定钢壳磁响应、材料或真实场梯度。每组样本不足以排名，仿真位移不能直接作为实测性能。
