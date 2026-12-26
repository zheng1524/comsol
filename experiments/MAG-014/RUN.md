# 复核与复算

使用 Windows、PowerShell 7、Python 3.13.12、NumPy 2.5.5、SciPy 1.18、Numba 0.68.1、Matplotlib 3.11、Pillow 13 和 contourpy。绘图默认读取系统微软雅黑，其他字体可通过 MAG_FONT 和 MAG_FONT_BOLD 指定。COMSOL_ROOT 指向 COMSOL 6.1 的 Multiphysics 目录。本机默认解释器和额外包目录见 [start.ps1](start.ps1)。

## 只核验，不积分

从仓库检出本分支，保留同级的 MAG-013。请使用 Git 原始换行，源码字节参与封存校验。进入 experiments/MAG-014 执行下列命令。干净检出不需要原始全场缓存。

```powershell
$env:PYTHONUTF8='1'
$env:PYTHONPATH='D:\workplace\crawl005-deps'
$py='D:\workplace\crawl002-env\Scripts\python.exe'
& $py -B -c "from evidence import verify; print(verify()['F'])"
& $py -B restart.py check
```

第一次核对原始输入、父子三场、预算、模型、时间和封存向量。第二次仅用 next_start 的材料文件和物理参数生成静止网格，校验初态、质量、刚件和几何硬检查。next_start 中包括对照件，配套 selection.json 标明用途。试件摘要位于 study/runs，完整轨迹的节点位移以 μm 整数保存，质心和刚件姿态为双精度。019 A 的公开轨迹从 013 读取。差分的正负场根据同一探针重新构造，散列保留，重复的完整运动轨迹不上传。

## 从空目录重新做一轮

仅在全新试验目录执行。将当前目录顶层的 py、java、config.json、protocol.json 复制到另一个 experiments/MAG-014，旁边保留固定版本的 experiments/MAG-013。不要复制现成 study、next_start、figures 或 local。按顺序逐行运行，遇异常检查后再继续。已有交接包时，在包根用 tools/check_inputs.py 自检，带 --baselines 的第二次检查只在封存两件之后执行。

```powershell
& $py -B check_queue.py
& $py -B discover.py
& $py -B freeze.py
& $py -B score.py
& $py -B -u front.py
& $py -B -c "from actions import dplan; dplan()"
& $py -B diagnostics.py
& $py -B -u controls.py B
& $py -B -u controls.py D
& $py -B pair_geometry.py
& $py -B -u comsol_pair.py
& $py -B -u worker.py check
& $py -B -u report.py front
& $py -B -u worker.py resume
```

以上命令对应本次已观察到的门槛结果，无外发。新版空目录将使用修复后的差分实现与 M1 边界。原运行允许 MAG013_CACHE 指向旧全精度父件缓存目录。没有缓存时额外计 1F，不能用量化轨迹替代。归档的实际原始标签在同级 MAG-013，014 运行产生的全精度中间态、反传数组、Java 嵌入表、mph 及原始控制台输出均在本机 local。根据 pair_geometry.py 可重新生成 COMSOL 输入。已有任务被中断时应保留同一账本，只恢复该任务。

## 原实验机后台

来自 experiments/MAG-014 的以下 PowerShell 命令分别读取阶段、重任务、最新日志和预算。

```powershell
Get-Content -LiteralPath .\local\status.json
Get-Content -LiteralPath .\local\process.json
Get-ChildItem .\local\queue-*.log | Sort-Object LastWriteTime -Descending | Select-Object -First 1 | Get-Content -Tail 12
Get-Content -LiteralPath .\study\budget.json -TotalCount 5
```

状态中的 pid 对应运行 Python 的进程。启动器可能另有 PID。COMSOL 期间 local/native.json 提供当前标签和原生 PID，日志在 local/<标签>/batch.log。每个自研正算和反传按周期落盘，预留在运行前原子写入。异常退出保留已计成本，按可验证的周期断点加一个周期保守计费。COMSOL 完整尝试按件扣费，不复用失去进程句柄的半成品。最多两个重任务同时运行。恢复不会用空任务的沙盒接替真实账本。

只在原任务已退出后才执行恢复命令。请求在阶段边界暂停可新建 local/stop_after_stage 文件，暂停后移除该标记再恢复。若有活动原生任务，先等待其退出。完整运行禁止用第二个控制器并发补算。

```powershell
& .\start.ps1
```

该脚本隐藏启动独立队列。已通过门槛的对照、加密、B2 与 COMSOL 配对依次执行。可处理的异常独立落盘并继续其余分支。前台检查点和后台收尾由 publish.ps1 在仓库根调用工作区指定的普通推送脚本。发生网络中断时在原工作树重新执行相应阶段的发布命令。文件已提交时只做推送与回读。

```powershell
& .\publish.ps1 final
Get-Content -LiteralPath .\local\verified-final.json
```

阶段回执为 local/verified-front.json。脚本比对 HEAD 和远端分支后，再从独立空对象库抓取分支及关键文件按 blob 核验，回执不纳入提交。

## 首次着地故障的配对复核

本次配对复核有独立入口。只核验归档结果时执行下列命令，无需 COMSOL 许可。两件的 321 帧位移来自整程求解，复核会从初始材料分布独立构造节点质量，并检查质心、支撑比和推进量。详见 [落地诊断](LANDING.md)。

```powershell
& $py -B audit_pair.py
& $py -B impact_plot.py
& $py -B stability_plot.py
```

原实验机的补查日志在 `local/pair-*.log` 和 `local/pair-*.err`。每个任务的原生进程和求解日志位于 `local/recheck_3163_019/`、`local/recheck_3163_019_A/` 下的 `pid.json` 和 `batch.log`。预算以 [账本](study/budget.json) 的预留与结算为准。仅在原机进程全部退出、原生结果与账本状态一致时，才可用 `& .\start_pair.ps1` 恢复本次配对及发布。它核对已留存的短算、输入摘要、整程源代码摘要及预算，跳过已完成项，沿用原有失败记录。主实验的 `start.ps1` 不负责这次补查。
