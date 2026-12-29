# MAG-017D ｜原执行说明（脱敏存档）

> 以下为历史执行方法，目录相对路径已适配 repro。批次已登记，禁止按此说明重新初始化或重复发算。COMSOL_ROOT 与 PRIOR_MAG017C 由本机环境提供。历史静态预览表、旧表格及原始日志不在当前发布范围。正式结果见[本轮报告](../README.md)。

将此包交给本机 Codex，要求它通读并执行 TASK_MAG_017D_stability.md，在七组筛查后停止。请使用此版本替代原先的 MAG017D_screen。脚本完全依赖 zheng1524/comsol 仓库指定版本的初始输入与映射器，压缩包本身不含原机动态结果、授权或 COMSOL。以下命令在新的 experiments/MAG-017D-stability 目录用 PowerShell 运行，使用项目已有 Python 3.10+、NumPy、SciPy、Numba、Matplotlib。不要使用 Python -O。每个命令返回即检查退出码和输出，失败时按任务书停发。

本次只做七组一次性筛选。CORE_STABILITY.md、STABILITY_STEP.md、load_pullback.py、stability_step.py 和 verify_trial.py 是后续优化的设计及独立数学测试，尚未与 COMSOL 伴随接口联调。规则采用 limits.json，动力学步长保持 1 ms，所有新输出改为 1 ms，保留 1201 帧。不要搬入旧 local/、旧 401 帧模型或旧输入清单。旧批次已开始时按任务书首段处理。

## 1　原机检查

先定位原来真正执行 MAG-017C 的目录。新工作树通常没有旧 local/ 日志。将下例的路径改为原机真实位置。旧日志缺失须记录，禁止重算。COMSOL_ROOT 指向含 bin/win64 的安装目录。检查同名工作树、分支、现有进程和运行账本。首次准备时 local/ 必须为新研究的独立目录。已有运行时可用 screen_batch.py status 查看进度，禁止重建。

~~~powershell
$prior = $env:PRIOR_MAG017C
# Set COMSOL_ROOT in the calling environment.
python -B test_field.py
python -B test_step_audit.py
python -B test_history.py
python -B test_motion_screen.py
python -B test_stability.py
python -B load_pullback.py
python -B test_stability_step.py
python -B verify_trial.py
python -B test_parked.py
python -B history.py --prior $prior
~~~

若原机有旧 study/evidence/A8A.npz，可在 local/ 目录创建后执行下行。该历史诊断保留旧 321 帧定义。它只复算历史窗口，不进入新评分。若旧数据缺失或哈希不符，记录缺口。results/017C_B1_contact.csv 仅来自 7e694d5 的 A8A，无法代表 B2。

~~~powershell
New-Item -ItemType Directory -Force -Path local | Out-Null
python -B contact_window.py --prior $prior --out local/old_contact.csv
~~~

## 2　准备并冻结七组

~~~powershell
python -B prepare.py --experiments ../..
python -B test_inputs.py
python -B test_guard.py
python -B test_integration.py
~~~

prepare.py 从固定提交的 experiments/MAG-017A/preserved 读取 plan_all.csv 和 inputs。它逐个核对输入与五个原始映射文件，并把映射器复制到隔离目录。新生成的输入、初始场表和校验记录位于 local/prepared。test_inputs.py 对七组检查两种牛顿设置生成的 Java 文本。test_guard.py 模拟启动、失败和停发。test_integration.py 用真实 G0 几何配合人工静止轨迹测试审计和图表。所有测试都不调用 COMSOL。

核对 inputs.json 的 matches_prior_table。null 表示没有已登记的旧表，false 表示需核查原机材料映射差异。核查环境、原始表和几何后再发算。canonical 字段只说明与本次封存表一致。B0 与 C0 的几何及材料必须完全一致。若准备中途报错，保留异常并检查，限一次有根据的修正。尚未冻结且未发算时可归档不完整的 prepared 目录并修复输入。启动过的研究不可重置。绘制输入图可使用下行，中文字体需系统支持。

~~~powershell
python -B plot_seeds.py --preserved ../../MAG-017A/preserved --out local/initial.png
python -B screen_batch.py freeze --prior $prior
python -B screen_batch.py status
~~~

检查 local/plan.json 的 history、newton、order、fixture_id 和文件指纹。原机证据缺失时默认 auto，强非线性策略仅在两日志同时满足判据时采用。核对原机 Java 及版本支持。旧故障两份日志应从原机读取，尤其不要把新工作树下空的 local/ 目录误当作原机日志缺失。需要的编译预检仅编译源码，不调用 comsolbatch。遇到核验冲突必须先查清。

## 3　单路发算

~~~powershell
python -B screen_batch.py run B0
~~~

运行器使用 comsolcompile 和 comsolbatch，参数为 -np 8。每条 run 命令仅处理指定的一组。每个本机目录 local/runs/组别 下记录 status.json、原始日志、输入和派生结果。批处理前独占写入 reserved.json，即使失败也保留。另记录进程号、峰值内存和实际核数，按任务书监控和汇报。运行器在进程结束后解析步序，没有主动中止运行中求解器的功能。发现首个异常时先冻结后续派发，安全保留已有进程和证据。

~~~powershell
python -B screen_batch.py status
python -B summarize.py
python -B plot_screen.py
python -B phase_views.py
~~~

每次读完诊断、检查无共性问题后，按 status 给出的 next 继续，依次为 C0、D0、N0、G0、R0、H0。每次沿用上面的 run 命令，仅替换组号。不要串联为无条件循环。仅 AUDITED 代表已通过数值审计，运动资格另见 motion.json。未通过且有物理异常的组需分析原因。REPORT_REJECTED 表示汇总层发现证据不一致，立即调查。motion.png 和各组姿态图仅使用通过审计的轨迹。

## 4　故障操作

运动判定出现 HOLD 时，当前组的数值结果留档，下一组会被拦截。停发检查模型和证据。仅在已确认该问题只涉及单个构型且不影响其余独立组时，使用 `python -B screen_batch.py review-hold B0 --note '实际核验记录与排除共性问题的证据'` 记录结论。HOLD 本身仍然排除。任何疑似共同错误，继续停发。REPAIR_ONLY 代表物理观察可解释、需要修复的个体，严格禁止以其分数冲抵不稳定或启动额外求解。

- 若只涉及离线解析或后处理，保留旧证据，先做一次有依据的修正。对已完整退出、原日志哈希仍匹配且状态为 STOPPED 的审计失败组，可用下列第一条命令复核一次。命令不启动 COMSOL。
- 确认发生真实缩步时，无需改写解析器，原组永久停止。仅在已经汇报且有证据排除共同原因时才允许第二条命令，记录真实理由，不可照抄占位文字。它保留失败并解除对独立组的阻断，不重跑原组。第二次失败停全批。两条命令均为条件分支，不能例行连用。
- 编译、崩溃、断电或许可等其他故障先停发并保全现场。批处理已启动时不得重发。若仅编译失败且可证明从未产生预留记录或 batch.log，保留编译目录后可在无物理或数值改动的条件下修一次环境并重新编译。无法证明未启动则保持停止。严禁删除占位。

~~~powershell
python -B screen_batch.py recheck B0 --note '实际的离线修正及证据'
python -B screen_batch.py isolate B0 --note '排除共性故障的实际证据'
~~~

## 5　结果与边界

- local/report/summary.csv 为固定七行，events.csv 逐个列出异常，sensitivity.csv 比较九组预定阈值，cycles.csv 为每个可信组六圈，work.csv 为预载、六圈和总计分芯分窗的功和力矩。REPORT.md 是自动数据摘要，需按任务书补齐中文分析与故障报告。motion.png 三列为净位移、承重位置和力矩。
- 各组的 *_phases.png 对齐第一和第六圈，在实际采样的 0°、88.8°、180°、268.8°、360° 展示外壳的侧投影。*_ends.csv 跟踪参考 X 最低和最高各 10% 外表面标记点的平均位置。端点运动仅作辅助，承重判定用接触量。时间曲线和投影不足以单独证明驱动因果。
- results/static_offline.csv 是独立离线预览，按未变形的初始网格和旋转磁极计算。ratio 为硬磁双芯合计直接俯仰力矩幅值除以绕初始整机质心的梯度力矩幅值。Fx0、Fy0 仅为两块硬磁芯在起相时的合力占重量百分比。没有接触动力学、起步或实际推进数据。
- 离线校验环境缺少 Numba，预览用 NumPy 重写了几何积分和插值核。已核对初始数组哈希、角度、几何键、体积、网格和可用的旧质心记录。五个有旧表的样本预览表未逐字节复现历史材料表，不能用作正式输入。包中 prepare.py 只接受原仓库的映射源码。data/ 的 B1 样本仅供无求解测试。
- 正式发算须用原机重建数据。本包未在 COMSOL 中编译或实算，旧 B2 的两份原始日志仍待原机核验。离线测试通过不代表真实动力学已经验证。


## 6　追溯旧实验

results/B1_contact.png、B1_cycles.csv 来源为 017C 旧场 A8A。results/old_updates.csv 为 017B 两条已接受更新，按旧时间窗重新积分。它们均采用 3 ms 采样，不参与本轮排序。静态预览 CSV 中的 fixture_id 来自上版 3 ms 输出配置，物理摆位相同。正式 1 ms 版本的 fixture_id 会不同。

~~~powershell
python -B results/audit_B1.py ../../MAG-017C/study/evidence/A8A.npz --out local/old_b1
python -B results/old_updates.py ../../MAG-017B/study/evidence
~~~
