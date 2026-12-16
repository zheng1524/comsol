# 复现与本机归档

## 先复核历史结果

在 Windows PowerShell 中执行。仓库分支 `experiment/continuous-spsa-003`，基点 43f036321286e57cebe25aac4dde13aa661ce493，冻结提交 3742d0e。采用本机已有环境，无需 LiveLink。使用其他机器时替换三个路径。Python 3.13.12，NumPy 2.5.5，Matplotlib 3.11.2。原生计算需要本机已授权的 COMSOL Multiphysics 6.1.0.252，接口探针和独立伴随例另需相应模块。绘图采用 Windows 中文字体。

```powershell
$repo = 'D:\workplace\comsol-public'
$sub = 'experiments/TASK-MAG-CONTINUOUS-SPSA-003'
$py = 'D:\workplace\crawl002-env\Scripts\python.exe'
$env:PYTHONUTF8 = '1'
$env:COMSOL_ROOT = 'D:\comsol\COMSOL61\Multiphysics'
Set-Location -LiteralPath (Join-Path $repo $sub)
& $py -m unittest -v
& $py spsa.py
& $py verify.py
& $py report_data.py
& $py findings.py
```

仅凭 Git 文件即可执行以上检查。脚本核对 11 个冻结文件的 SHA-256、工况和符号流、零扩维的模型一致性、评分和配对更新、释放决定、复评与数值核验身份，并从压缩迹线重算运动读数。它不会调用 COMSOL。使用 LF 读取源文件，换行转换会改变校验和。配套的 [实验协议](FROZEN.md)、[运行例外](CONTINUATION.md)和 [灵敏度诊断](SENSITIVITY.md)分别记录了数值设置、启动故障处理和独立小例。

本机还有大文件，可以追加下列检查。请在本轮归档目录中直接读，另开空目录做新求解。留出点的个别结果不能用于重设参数后再宣称盲测。

```powershell
& $py verify.py --local
& $py inspect_runs.py
& $py contact_check.py
& $py archive_check.py
Get-FileHash -Algorithm SHA256 -LiteralPath .\local\baseline\case_Robot.mph
Get-FileHash -Algorithm SHA256 -LiteralPath .\local\A_nominal\case_Robot.mph
Get-FileHash -Algorithm SHA256 -LiteralPath .\local\N_nominal\case_Robot.mph
```

## 从账本单独重建一个构型

同一目录中的 `rerun_case.py` 取出完整几何、实际工况及求解参数。在独立输出目录重建模型，从静止求解、导出节点并比较 S。使用新名字可多次独立重算。末尾的续读命令只校验已完成作业。任一历史 ID 都可替换 zero，例如 A_nominal、D_H1 或 A_half。编译失败的端点没有可作差的原始成绩，重建它们不会更改历史。

```powershell
$single = 'rerun_' + (Get-Date -Format 'yyyyMMdd_HHmmss')
& $py rerun_case.py zero --folder $single
& $py rerun_case.py zero --folder $single --resume
```

## 从头执行

为避免覆盖证据，另建独立副本。以下从本分支的工作目录只复制顶层代码和设置，排除已提交结果。后续命令默认当前目录为该空白副本。在本机交互式 PowerShell 运行时应使用有 COMSOL 用户配置的账户。执行期间不要从第二个窗口启动同一归档的控制器。

```powershell
$dest = Join-Path $repo ('experiments/rerun003_' + (Get-Date -Format 'yyyyMMdd_HHmmss'))
New-Item -ItemType Directory -Path $dest -ErrorAction Stop | Out-Null
$here = Join-Path $repo $sub
Get-ChildItem -LiteralPath $here -File -Force |
    Where-Object Extension -In '.py','.java','.in','.json','.md' |
    Copy-Item -Destination $dest
Set-Location -LiteralPath $dest
& $py -m unittest -v
& $py spsa.py
& $py native.py Probe probe2
& $py native.py reopen reopen local/probe2/case_Strip.mph
```

COMSOL 生成的 MPH 名含模型标签。若手动在原生批命令中指定 `-outputfile probe.mph`，探针输出会命名为 `probe_Strip.mph`，本机首次归档使用此名。新脚本默认 `-outputfile case.mph`。探针只验证接口、弯曲方向及重开通路，定量磁载核查用下列自由条与静态伴随例。

```powershell
& $py solve.py controls strip slider off
& $py solve.py baseline free zero
& $py evaluate.py controls baseline
& $py batch.py resolution.json --workers 3
& $py batch.py sampling.json --workers 1
& $py batch.py pair.json --workers 2
& $py batch.py pair_half.json --workers 2
& $py pilot.py demo --resume
```

`solve.py` 先创建批处理脚本和原始日志，`evaluate.py` 只读已完成日志。前两批每批多个模型，程序逐个移除和重建，批末 MPH 只包含末件，所有已读件各有节点文件。之后的 `batch.py` 自动完成两步并生成回执。若预检门槛不通过，控制器会停止。demo 先读取已经生成的同工况正负端点，然后单独提交更新中心。预检不会改变正式起点。

以下可在 demo 之后直接跑完整批次。也可先执行第一条，只跑每组第一轮，再用第二条续跑。也可以在已完成全部排队作业后再执行第二条，核验断点重放。最后一条为只读进度查询，运行中可随时执行。

```powershell
& $py stagger.py train 1
& $py stagger.py full
& $py quarter.py B A F D N --resume
& $py monitor.py
```

`stagger.py full` 是本机中断后实际运行的续跑命令。它按固定协议将新编译的启动时间错开至少 5 秒，参数与工况不变。`stagger.py train 1` 只跑第一轮。`quarter.py` 在新副本中一次性执行五项额外诊断，顺序不影响分数。本机原归档用 finish_background.py 将额外诊断与主批次并行，已有模型的路径用 --resume 复核。

`resume.py full` 调用等价的 `pilot.py full --resume`，并先为明确未进入求解的 Equinox 编译锁超时保留原始记录、补记 batch_exit=null。已出终态的失败占用名额。每次续读核对输入、生成源代码、模板、程序版本、读数器、记录和已保存的原始节点散列。遇到无终态记录、输入指纹冲突或原始数据损坏会停止，需先核查故障。重放过程中 history.json 按轮重写，不要在已完成目录使用 --until 缩短历史。若只想核验已归档数据，请运行 verify.py。

四组各分配 24 个端点，独立复评 30 件，最终数值核验 16 件。控制器零复用训练端点，在落盘 centers.json 后才给所有中心生成复评任务。原批首次并发遇到 3 个编译启动失败，另有会话中断的 6 件未到终点。只在此次恢复中使用过 recover_session.py，需有专用的只读中断快照，不属于常规重算步骤。新运行通常不会遇到同样的故障，四组后续中心均可能不同。复现当时的更新用历史账本和 verify.py，复算当时的几何用 rerun_case.py。不要人为制造相同的锁故障。历史与新试验分开保存。

## 原生模型与灵敏度

在有相应模型且目标标签未被占用的副本里执行。重开使用 `-norun`，验证全部已存解块的 SHA-256。Java 类、日志及返回数据放在各自标签目录。短时探针的第二阶位移版本预期在反向求解失败。split 开头的标签采用速度辅助变量。两个例子均不参与训练与复评。

```powershell
& $py native.py reopen verifyZero local/baseline/case_Robot.mph
& $py native.py reopen verifyA local/A_nominal/case_Robot.mph
& $py native.py reopen verifyN local/N_nominal/case_Robot.mph
& $py native.py Adjoint adj2
& $py diagnostic.py bdf3
& $py diagnostic.py split1
```

## 重新统计与出图

需有本机完整 local 与 results/raw 两个目录，或已在空白副本完成整批求解。命令不会在缺少本地轨迹的 Git 副本中补造前向结果。单独重画参数与分差曲线只需 history.json 和冻结配置。

```powershell
& $py collect.py --complete --traces
& $py verify.py --local
& $py inspect_runs.py
& $py contact_check.py
& $py archive_check.py --write
& $py report_data.py
& $py findings.py
& $py charts.py --complete
& $py progress_figure.py results
& $py figures.py results zero updated
Copy-Item -LiteralPath results/figures/designs.png -Destination results/figures/demo_designs.png
& $py figures.py results zero A_nominal
& $py viewer.py
```

本机可选的离线界面检查依赖 Playwright 及 Edge。回放文件本身双击即可，数据均在页面内，无服务器依赖。

```powershell
$env:PYTHONPATH = 'D:\workplace\crawl005-deps'
& $py test_replay.py
```

## 归档索引

下列路径均相对本实验目录 `D:\workplace\comsol-public\experiments\TASK-MAG-CONTINUOUS-SPSA-003`。

| 文件 | 内容与单位 |
|---|---|
| [evaluations.jsonl](results/evaluations.jsonl) | 一行一名额。ID、组、阶段、种子、符号、掩码、实际半径、z、xi、材料与几何积分、求解状态、S/Q、计时、散列和日志路径。S/Q 缺失为 null。active 和 probe 用从 0 开始的坐标索引 |
| [updates.csv](results/updates.csv) 与 [history.json](results/history.json) | 每对分差、归一化联合方向、半径缩放、中心、探测与确认理由。历史数组按组、按轮，CSV 另含一行 demo |
| [cycles.csv](results/cycles.csv) 与 [traces.csv.gz](results/traces.csv.gz) | 逐周期步长、回滑、支撑和拱高，整机逐输出时刻的质心、反力、速度、姿态等。位置 mm，时间 s，力 N，速度 m/s，冲量 N·s |
| [cross.csv](results/cross.csv)、[summary.csv](results/summary.csv)、[resolution.csv](results/resolution.csv) | 全部独立复评、相对 B 的同工况差值、共同与留出分开计数、四种名义复核。δ 只在名义点估出 |
| [node_audit.csv](results/node_audit.csv)、[field_checks.csv](results/field_checks.csv) | 导出节点的独立空间积分与动量诊断，连续磁矩、体积、支撑持续时间。附加诊断不改入组与排序 |
| [paired.csv](results/paired.csv)、[group_scores.csv](results/group_scores.csv) | A 减各对照的同工况差与数值复核差，分组均值仅在稳定样本上计算 |
| [screening.csv](results/screening.csv)、[training_summary.csv](results/training_summary.csv) | 筛选统计及原单位门槛、更新和失败计数 |
| [time_refinement.csv](results/time_refinement.csv)、[contact_check.csv](results/contact_check.csv)、[低支撑明细](results/contact_zero_frames.csv) | 追加时间步、底边解析压力积分及合并采样窗口诊断 |
| [provenance.json](results/provenance.json) | 原归档时间顺序、独立断点重放、解块和单次重建验证。复制后的文件时间可能变化，核对内容以散列与控制器重放为准 |
| [cost.csv](results/cost.csv)、[diagnostics.json](results/diagnostics.json) | 每个原生批次的时间与状态，另列开发与伴随探针。setup 已含 mesh，wall 已含编译和原生批处理，CLI 保存时间仅整秒。多件批次不逐件累加同一 wall |
| [models.csv](results/models.csv) | 本机 MPH 相对路径、字节数、SHA-256。基准 local/baseline/case_Robot.mph，代表候选 local/A_nominal/case_Robot.mph |
| `local/<批次>/` | 仅本机。input.json、生成 Java 与 class、编译和批处理日志、timing.json、records.json、回执及 MPH。缺失解的故障看 compile.log 或 batch.log |
| `results/raw/<ID>.npz` | 仅本机。t、xy、cells、kind、bottom、com、normal、arch、pose 和原生 data。xy 为当前节点坐标，单位 mm。单元材料 1 软、2 磁、3 电池、4 PCB。data 列按 Crawl.java.in 导出表达式排列。散列在逐次账本 raw_sha256 |

所有图均由已保存状态或显式连续设计函数生成。回放保留计分段的 60 帧/周期及起始帧，共 241 帧，轮廓坐标量化至 1 µm，支撑比例按相邻两帧间的 2 ms 区间计算。数值判据使用每周期 60 帧的原始主设置，不依赖显示像素。
