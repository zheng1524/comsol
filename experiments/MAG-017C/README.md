# MAG-017C ｜ B05 本机测速与单轮信赖域更新

[中文进度与结论](REPORT.md) · [任务书](TASK_MAG_017C.md) · [协议](protocol.json) · [逐次数据](study/runs.csv) · [启动账本](study/budget.json)

本工作树从 [017B 固定交付](https://github.com/zheng1524/comsol/commit/fed366451c24ecc12d64df9e680eca1bf9031b54) 创建，仅使用 B05_paired 的第一轮接受构型 B1。此处 B2、B2s 是 **017C 的一轮候选及其旧角度对照**。上轮同名设计和旧解均不进入本轮测速、梯度或更新。跟踪 017C 的远端分支为 [experiment/mag-017c](https://github.com/zheng1524/comsol/tree/experiment/mag-017c/experiments/MAG-017C)。

## 状态与操作

在原机 PowerShell 7 中执行。状态命令只读。每个实验仅一份预算，软暂停保留已发出的进程至结束。续跑保留所有编号、首发时钟、已验收批和停止标记。STOPPED 分支永不随常规续跑恢复，终态文件 study/end.json 存在时也不再计算。可执行文件与路径配置见 env.ps1、native.py。

~~~powershell
Set-Location -LiteralPath 'D:\workplace\mag-017c\experiments\MAG-017C'
& .\status.ps1
Get-Content -LiteralPath .\study\runs.csv -Encoding UTF8
Get-Content -LiteralPath .\local\publish.log -Tail 12
~~~

需要暂停时执行下行。后台工作进程由 Start-Process 独立启动，关闭终端后可运行，前提是机器开机且保持唤醒。断电或重启不会自动恢复，有未结算预约时拒绝再次派发。

~~~powershell
New-Item -ItemType File -Path .\local\PAUSE -Force
~~~

确认已退出并适合继续时执行下行。若同时存在外部 COMSOL 求解或可用内存、磁盘不足，工作程序会暂停或跳过相应配置。已完成的批次绝不重复启动。

~~~powershell
& .\start.ps1 -Mode resume
~~~

每路原生日志在 local/batch/编号/batch.log，按 GB18030 解码。总控进度见 local/status.json、local/owner.json，首个受监督基准见 local/first.log 与 local/first.err，后续日志为 local 下带时间戳的 log、err。进程号、原始日志、模型、完整形变与梯度只留本机，勿将 local 推送。最近一次发布核验写入 local/verified.txt。网络中断时保留本地提交，退出控制器后可单独补推。

~~~powershell
. .\env.ps1
& $py -B verify.py --local
if ($LASTEXITCODE -eq 0) { & .\publish.ps1 -Stage recovery }
~~~

仅核对仓库中的轻量证据可省略 --local。脚本复算启磁后六圈净推进、首圈回退、末两圈均值、轨迹、每批墙钟、启动数、重叠、停止标记、五项预测及决策。加 --local 还核对原始日志、梯度哈希、隐式场及材料表的点积、修复后真实双向表面 RMS。离线验证不调用 COMSOL。

## 复现与预算

原机为 Python 3.13，依赖 NumPy、SciPy、Numba、Matplotlib、Pillow、contourpy 及 psutil 6.1.1。本次仅将 psutil 安装进本工作树的 local/deps。新环境请调整 env.ps1 中的解释器与依赖位置，并将 COMSOL_ROOT 指向本机安装目录。需要 017A/preserved 和 017B 的已提交证据。新实验应在无 study/budget.json、无 local 运行记录的独立检出中启动。已有账本不得删除或重置。原机执行次序如下。

~~~powershell
. .\env.ps1
& $py -B -m pip install --target .\local\deps --only-binary=:all: psutil==6.1.1
& $py -B bootstrap.py
& $py -B machine.py
& $py -B dry_test.py
~~~

核对三项输出都成功后执行首次基准。supervise.py 只允许空账本且锁定首个 2×1 任务。原机前台跟踪基准结束并检查后，再启动独立控制器。可选的 offline_test.py 在临时目录中使用原机 017B 节点档案和合成梯度做软件集成测试，不能代表原生伴随结果。

~~~powershell
& $py -B supervise.py
if ($LASTEXITCODE -eq 0) { & .\start.ps1 -Mode all }
~~~

- 原生 COMSOL 批处理从首次预约开始，8 小时或 18 次先到即停发，上限 4 路且请求总数不超过 8 个物理核。每路独立生成 Java、编译、同步过栅栏、独立临时目录和输出。编译计入端到端时间。启动预算保守地在调用 comsolbatch 前原子记账，失败、并发实例和复验各占一次。已发出的任务允许自然结束。
- F2、F4、F8 表示 2、4、8 核单路，P22、P42、P24 依次表示 2×2、4×2、2×4。R 表示有计划的重复，X 是有记录的针对性复验，最后一个字母区分同批实例。A2、A8 为串行两端伴随，ADJ 为并行两端，REF8 为可选 2 核伴随对照，J 为联合候选，CTRL 为新形状配 B1 原角度。
- 先核对 F2，再测原并发对照和单路。按已测单路中位墙钟选择更新配置。若同核数双路已经合格，双路耗时低于单路的 1.32 倍且内存允许，则同发两端。1.32 是根据两端长度差预置的调度估计。额外测速所用保留量按最快单路 4.25 倍加 420 秒估算，覆盖双端、一次独立验证和可选对照。派发前可用内存预留 0.48 GiB，每路另需已测峰值和 0.82 GiB 的较大值，伴随再加 0.32 GiB。未测配置与原因见报告和 study/resources。
- Python 的 BLAS 与 OpenMP 保持 1 线程。求解子进程移除这些约束，由 COMSOL 的 -np 指定。日志核数和进程树累计 CPU 秒 / 墙钟秒分别表明实际配置和负载，后者允许低于申请核数。每秒累计进程树 RSS 峰值，包含共享页，约 3 秒记录一次轻量样本，列依次为时间、累计 CPU 秒、累计 RSS 峰值 MiB、已观测进程数和瞬态步号。真实并发要求启动相差小于 5 秒，求解时间交集大于 30 秒，并有至少三段同步增长的 CPU 和步号证据。
- 正算的单次比值只与相同口径的本轮 2×1 比。吞吐按全部有效实例除以整批总墙钟，包含失败、等待、验收。重复测速按中位时间和实测范围报告，不宣称统计显著性。单轮实测从更新用伴随开始至候选决策，含提案与封存，排除独立测速和事后对照。重复性与轨迹比较分别要求 D₆ 绝对差小于 0.001 mm/周期、各坐标最大差小于 0.005 mm。重复同终点梯度核对相对范数 10⁻⁵，近零绝对容差 10⁻⁸。
- 所有结果逐路验收。异常分支先冻结，只有明确缩步可作一次牛顿设置修正，普通步长仍为 1 ms，保持容差、采样和物理。复验失败或没有可行修正即持久停止，提交简报，隔离其余任务。出现实测明显反向时复核场差、弧度、六圈单位和接触，未找到可修正原因就停止。正常拒步不再尝试。启动前的[隔离演练](study/dry_test.json)检查停发、持久化、报告和续跑隔离，也验证两个分配例和接受后减半的例子。

## 物理、计分及更新

1. 以 017A 保全输入和 017B 的 B1 增量补丁逐位还原，核对设计键、实体芯体积顺序、磁矩、网格、装配和材料表。实际输入用 [B1 全精度角度](study/design/B1.json)，实体芯 1 在较小 X 侧。[制造与网格检查](study/static/B1.json) · [独立体积补偿及材料表差分](study/static/B_transpose.json)。
2. 固定地面和磁源中心，沿 +X 推进，Z 为横漂。均匀 XY 圆场在实验室坐标系内绕转，正 X 余弦起相，幅值约 23.717 mT，磁源不随整机平移。沿用干 ABS、μ=0.52、T=120 ms。均匀场忽略真实空间梯度。做实物对照时应固定磁体中心、初始距离与相位，记录沿程场强和启动波形。
3. 混合位移速度弱式，Q1，手动 BDF2，1 ms，rtol 10⁻⁶，每 3 ms 取样。0–2T 从静止无场沉降，2T–3T 平滑启磁也计入目标，至 8T 共 321 帧。用整机质量矩除以质量，按 m 到 mm 换算。帧 80 到 320 共 241 帧。S₆ = X₃₂₀ − X₈₀，D₆ = S₆ / 6，末两圈均值仅作持续性诊断。前两圈允许回退，另查侧倾、横漂、滑移和离地，4T–8T 保留逐圈正向、衰减和承载要求。判据只约束所采样的瞬间，不能排除更短离地。config.json 是输入哈希所需历史原件，实际步长、目标与并发以 protocol.json 和求解代码为准。
4. 2T 和 8T 从零状态独立求原生伴随。用 (∇X₈ − ∇X₂)/6，保留沉降形态导数。无场角导数须近零，8T 检查磁化响应与同一瞬态伴随的独立应力探针。8T 伴随前向解提供亲本基线。三面经体积补偿反传、独立投影和 2 mm 平滑，每面按面积 RMS 0.010 mm 定标。每芯整芯转角按 0.20° 定标，点积用弧度。单位收益低于数值噪声的方向置零。按五项单位收益向量归一化分配同一半径。
5. 保持刚件位姿、各块体积、固定制造底面，修复脱模和体积，检查峰值 0.13 mm、覆胶、间距、连通、引线、桥厚与掩膜。用双向零面投影重测 RMS。静态超界仅允许一次针对性缩短。最终预测 P 按修复后的场差及实际弧度求五项点积。ε = max(0.003, 5e_repeat, 2e_map)，其中 e_repeat 为所有本轮合格 B1 8T 正算与伴随前向分数的极差，e_map 为三面点积和与材料表预测的绝对差。所有量按 mm/周期。分辨门槛不等于模型误差上界。
6. 仅 P > ε 才从静止独立验证。过制造、数值、运动和风险门槛后，若实测 A > ε 且 ρ = A / P ≥ 0.1 则接受。ρ < 0.4 仍减半，0.4–0.75 保持，超过 0.75 还须实际半径达到 0.8Δ 且没有临界风险才增到 min(1.5Δ, 2)。只记录建议值。若有新形状配旧角度的合格独立对照，可按先改形后转角拆分实测，第二项含交互。无对照时只报告联合实测。

## 许可核查

已只读核查本机程序版本、FlexNet 许可工具版本与指令类别。[脱敏摘要](study/license_summary.json) 显示本地文件有 uncounted 特征且未见活动 SERVER 指令，不能据此确定 CPU、NSL、FNL 或具体校方合同。ModelUtil.hasProduct 查询及真正的 2T / 8T 伴随成功是两类证据。表中许可等待单列日志显式排队信号、产品查询时间和启动至首次查询回执的采样上界。启动开销含 JVM 等工作，无法从标准日志单独确定纯许可等待，未见排队信号也不填零。

官方对多种许可提供同一用户本机多会话，FNL 支持云计算。[COMSOL 许可类型说明](https://www.comsol.com/products/licensing) 学术用途还要遵守学校合同和学术附录。[COMSOL 学术授权说明](https://www.comsol.com/legal/academic-licensed-rights) 学校授权在第三方云主机的适用性为未知，未租机、付费、复制授权或变更系统设置。
