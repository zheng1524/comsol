# MAG-017B · 外壳、双芯和两整芯磁向联合更新

[结项复核与贡献分析](CONTRIBUTIONS.md) · [简报](REPORT.md) · [前台交接](HANDOFF.md) · [逐次启动](study/progress.csv) · [等尝试数比较](study/matched.csv) · [任务书](TASK_MAG_017B.md)

固定起点为 [0dace8d](https://github.com/zheng1524/comsol/commit/0dace8d7a00e2d487ff9b66e26b19e4137c51191)。MAG-017A 的初筛数据只作参照。只有本分支原生求解且通过检查的结果进入有效比较。编号首字母 B、N、R 分别为 B05_paired、N17004_common、R2_corrected_native，C、D 为 B05_common、B03_common。0 为起点，1 至 4 为尝试序号，a4、a8、v 表示两个终端伴随与独立正算，x 表示有记录的重试，s 为新形状配原角度。

## 四轮构型与运动

| 案例 | 真实改形 | 推进与风险 | 同相位回放 |
|---|---|---|---|
| B05 配对磁向 | [初形与四次提案](figures/B_history.png) | [曲线](figures/B_risk.png) | [4T–8T](figures/B_replay.mp4) |
| R2 修正原向 | [初形与四次提案](figures/R_history.png) | [曲线](figures/R_risk.png) | [4T–8T](figures/R_replay.mp4) |

B3、B4 均为 B1 的缩步提案。两次验证及各自的数值复核均出现非线性缩步，图中标为仅诊断。R0 代表 R2_corrected_native 的初形，R1 至 R4 分别代表它的四次提案。用原机本地完整场重建 R 系列图像及回放时，可调用 views.draw_case('R')。

## 查进度与续跑

在原机 PowerShell 的本实验目录执行。状态命令不会启动计算。正常完成和命中预算后无需续跑。

~~~powershell
Set-Location -LiteralPath 'D:\workplace\mag-017b\experiments\MAG-017B'
& .\status.ps1
Get-Content -LiteralPath .\local\owner.json -Encoding UTF8
Get-Content -LiteralPath .\study\progress.csv -Encoding UTF8
~~~

队列退出且故障已处理时用下列命令。现有合格结果依照编号和输入哈希复用，预算不重置。若有未结束的原生进程，恢复程序会拒绝重复求解。保留 local 目录，远端轻量资料不足以接续未归档的大场。

~~~powershell
& .\start.ps1 -Mode resume
~~~

- 首次运行需要 MAG-017A/preserved 和 MAG-017A/study/results.csv，读取路径相对于本目录。env.ps1 指定实验解释器和依赖。原机为 COMSOL 6.1.0.252，含 Optimization Module。新工作区先运行 preflight.py 构建输入、掩膜和静态差分。dry_test.py 仅用隔离临时目录与合成权重测试提案和重建，不启动 COMSOL。
- start.ps1 支持 first、two、all、resume。前两种只跟踪 B、N 到指定尝试数，all 接续到全部轮次，resume 也复核先前异常暂停项，已达到任务书修正上限的 N 标为 persistent，仍保持暂停。状态见 local/status.json、local/owner.json，标准输出与错误在 local 下按时间戳分开。第一对 4T 使用 local/start4.log。原生日志为 local/batch/编号/batch.log，采用 GB18030 读取。
- soft pause 用 New-Item -ItemType File -Path .\local\PAUSE 请求。已发出的任务保留到退出，后续命令 resume 会清除此标志。进程脱离终端运行，需要主机保持开机唤醒。控制器用排他锁，两路各 2 个核。首次 COMSOL 批处理发出时记时。编译不计，预约的求解即使失败也计入，20 小时或 40 次先到停止派发。每个主例最多四次联合提案，拒步计一次。先完成跟踪组，再轮转并优先补齐较少轮次。两个单次对照及一次消融排在主例之后。
- 若手动网格缩步或前向中断，保留原记录，非线性迭代上限可从 48 提至 80，自动牛顿阻尼下限设为 10⁻⁷。N0 在 389.25 ms 等处减步，480 ms 落在步内。N0a4x 设置阶段因 useratelimit 属性不可用终止，计入启动。N0a4y 删除此属性，采用 0.5 ms 指定步长，仍每 3 ms 输出。两份 4T 均未通过全域 J 余量和终步检查。N 触发修正上限，diagnose.py 单独重建 2T 至 4T 诊断图与回放。物理、容差不变。跨案例的差距存在时间离散差异，不能当作同一步长下的精确差距。未通过数值检查者单列。解析故障先检查原始导出，禁止改动账本以重复派发。异常暂停仅隔离受影响的案例。详见 study/blocked 和 study/retries。
- 自动复核、提交和普通推送记录在 local/publish.log，最近核验的远端 SHA 见 local/verified.txt。网络故障保留本地提交，恢复后运行下列命令补推。已有任务在运行时先查看状态，避免并发发布。

~~~powershell
. .\env.ps1
& $py -B verify.py --local
if ($LASTEXITCODE -eq 0) { & .\publish.ps1 -Stage recovery }
~~~

## 计算与接受规则

1. read_seeds.py 在隔离导入路径中按 preserved/plan_all.csv 的 run_id 调用 bind17.inputs。检查封包 SHA、input_id、芯号和体积。B、N 禁止用几何 JSON 的原角度覆盖运行表。每个实例从自己的初形冻结网格与尾单元掩膜。config.json 为保全包的输入哈希所需原件，其中的初筛时间步不参与本轮。实际原生参数见 protocol.json、Robot17.java 和 first.py。
2. 保留 MAG-016 位移–速度混合弱式、Q1、BDF2、1 ms 指定步长、每 3 ms 输出。干 ABS，μ 为 0.52，周期 120 ms，XY 圆场幅值 √562.5 mT。重力前半周期加载，2T 到 3T 三次包络开启磁场，角度为各芯材料参考系常数。刚性嵌件的初始装配锁定，随体位移从 Q1 场读取。两个求解均从零位移和零速度开始。
3. 每个终点同时使用九列不连续控制场和两整芯角增量。ma14、mb14 按两个独立参数求值。每个分量用芯体积积分回读，校验 105000 A/m 和芯序。额外两个零幅值参数在弱式驱动应力处独立注入磁化向量中心差分方向，角步为 10⁻⁵ rad。两条链在含完整磁场启动的 480 和 960 ms 轨迹上分别对比，零参数时应力不变。这检查磁化链及动态载荷响应，两条链共享瞬态伴随，不能替代整条非线性轨迹的有限差分。
4. D = [Xcm(8T) − Xcm(4T)] / 4，单位 mm/周期。8T 伴随的前向轨迹提供 D。两个终点客观量和前 4T 轨迹分别复核，重复 D 差小于 0.001，最大质心坐标差小于 0.005 mm。以 (g8 − g4)/4 合成表梯度与弧度梯度。表梯度依 MAG-016 的 N Nᵀ 标定还原，再按当前亲本的外壳、双芯和刚件五个体积偏移做转置。静态检查见 study/static。体积法向导数使用 2×10⁻⁷ mm 中心差分，网格零平面两侧的四面体都计入。
5. 三张隐式面均在局部法向尺度预处理，固定制造底面，做独立定体积投影、2 mm 平滑、Z 向脱模修复和体积求根。初始联合均方根目标 0.018 mm，峰值 0.13 mm，两角按共同尺度归一，每芯至多 2°。不强制任何变量变化。修复后检查连通、桥厚、间距、引线、PCB 1.5 mm 连续覆胶、位姿及各芯体积。新增与收缩体积由新旧分片线性实体相交后逐四面体裁切求得。
6. 五个一阶项由修复后实际场差与两角弧度差点乘得到。验证前写入 study/prediction 独立文件并保存 SHA。独立从静止正算 8T 后才判定。保留 MAG-016 数值门槛，运动门槛见 protocol.json 和 judge.py。四个计分周期均需正向，检查衰减、侧倾、横漂、同向持续侧滑、离地、接触与承载。法向载荷用 160 个左端采样和竖向动量平衡复核。更短离地、步内连续时长未知。相距 1T 或 2T 的姿态差为同相位同一批材料节点扣除质心平移后的质量加权均方根，含转动及弹性变形，同时记录 PCB 旋转角差。仅作观测。
7. 风险到门槛 75% 附近时，接触事件及离散判据导数缺乏校验，采用保守半步并拒绝继续增加临界风险的提案。D 分辨参考取 0.003、5 倍重复误差、2 倍形状预测与有限表差预测的偏差、10⁻⁶ 的最大值。该值是工作判据，不能代表网格收敛误差上界。合格且超过分辨参考才按提速接受。初始运动失稳时单独标恢复，首次合格不记增益。拒步保留原梯度及亲本再缩半步。
8. B、N 的同尺度构型图、风险曲线与 4T–8T 固定地面坐标回放由 views.py 生成到 figures。左侧为实尺度装配，右侧颜色是亲本零面到提案的有符号位移。动画将三维材料截线与刚件表面点通过 Q1 插值送到当前帧。无位移放大，风险图横漂使用单独的放大纵轴。

## 复查范围

- study/design、study/patches 和上一轮保全输入可无损还原每轮隐式面。study/history 保存当前亲本与两端一致性，study/surface 为轻量抽样。完整角度导数见 study/runs，完整九列表梯度、三张面梯度、节点时序与日志保留在 local，关键数组附哈希。
- study/evidence 保存 3 ms 全序列的质心、法向力、材料行列式、姿态和同相位差等。study/rounds.csv、motion.csv、cycles.csv、matched.csv 由逐次证据重建。verify.py 可离线复算推进、四段分解、角度点积、接受路径和计数。原机加 --local 还能回查原生日志、完整梯度与形变点积。
- 只有同一新形状沿用旧角度的独立正算能分解该条路径的实测收益。其余分项保持预测身份。数值模型结果不代表实物测试。
