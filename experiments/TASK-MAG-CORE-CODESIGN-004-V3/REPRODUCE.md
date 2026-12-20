# 本机复现与停机恢复

## 本轮已完成

截至 2026-12-19 15:37，本轮前向启动额度 100/100，已停止。2026-12-20 仅做离线验收，未启用 COMSOL。下列验收命令可以在本地提交的独立副本中运行，计算结果见 [README](README.md)。源文件冻结清单只覆盖实验程序，验收程序放在 acceptance/，没有改写求解和更新代码。

## 查看本轮

Windows 11 本地环境，COMSOL Multiphysics 6.1.0.252，Java 原生批处理，无 LiveLink。Python 3.13.12，NumPy 2.5.5、SciPy 1.18.1、Matplotlib 3.11.2。本任务目录下的脚本只读写本任务。不要在已有调度器运行时另起控制器。后台进程不会自动提交 Git。

```powershell
Set-Location -LiteralPath 'D:\workplace\comsol-public\experiments\TASK-MAG-CORE-CODESIGN-004-V3'
$py = 'D:\workplace\crawl002-env\Scripts\python.exe'
$env:PYTHONUTF8 = '1'
$env:COMSOL_ROOT = 'D:\comsol\COMSOL61\Multiphysics'
& .\status.ps1
Get-Content -LiteralPath local/driver.out -Tail 15
Get-Content -LiteralPath local/driver.err -Tail 10
Get-Process -Id ([int](Get-Content -LiteralPath local/driver.pid)) -ErrorAction SilentlyContinue
```

账本主记录在 results/attempts/ 中，先原子写 started，再回写含 SHA-256 的完成回执。ledger.jsonl 是每次完成时的合并视图。status.json 在阶段边界刷新。budget.json 由五个 B、P2、P3、P4 计时得到。每个在途作业先占满超时预算，未结算时间不得当作可用。首次 P1 在组装时检测到辅助压力分量绑定错误，已计费且同输入技术恢复已用。其使用旧版程序，未参与成绩。无求解的首次外部文件读取也被 COMSOL 拒绝，保留了计时。此后均串行编译嵌入参数的类，不调整安全设置。

## 完成后只读复算与作图

```powershell
& $py -B audit.py
& $py -B acceptance/finalize.py --plots
& $py -B rebuild.py input results/attempts/008-CTRL-P3.json
& $py -B rebuild.py project results/centers.json
```

以上均不会调用 COMSOL。audit.py 离线重放 8 轮及 26 项差值，优先使用原始场文件，没有原始场时自动改读压缩轨迹。验收入口 acceptance/finalize.py 单独核对协议、回执、训练、分配、配对与已导出的结论，重建 4 个 STL、数据表和中文报告。加 --plots 会从已提交数据重建图表。该入口校验本轮协议 SHA-256，报告里的特定数值和解释只适用于本轮。投影复建写入 local/projection_rebuilt.json，输入复建只写 local/reconstructed 下的 job.dat 与 Java 文件。

### 持有本机原始证据时的完整验收

```powershell
& $py -B acceptance/verify_raw.py
& $py -B audit.py
& $py -B acceptance/finalize.py --plots
```

verify_raw.py 只读 local/ 和 results/traces/，复核原生日志、MPH 散列和只读重开的解块。对所有完整轨迹用独立 6×6 积分重建整机质心，再用 8 点底边积分核对反力与冲量。输出 independent.csv、cycles.csv、models.csv、step_corrections.npz。Git 副本已包含这四份验收证据，缺少本机大型模型时可直接运行前一节的便携验收。压缩轨迹保留 481 帧质心与接触积分，控制 P1 保留 101 帧。名义展示组另外保留末周期四相位场、曲率、支撑区和中线高差。只有原始场能独立重做全部空间积分。

原始原生文件在 local/ 下按 attempt_id 建目录，见 cost.csv 和对应回执。完整 Q2 场在 results/traces/，轻量轨迹在 results/compressed/。cm 为 mm，t 为 s，resultants 前八列依次为 t、质量、当前一阶质量矩 x/y、线动量 x/y、相对 (12,4.35) mm 的角动量和磁力矩，均为 SI。contact 各列是左右支撑、切向力、切向功率、法向功率、压力加权滑速积分、参考接触边总面积。接触功率积分为 J。原回执中 slip_mm 实际量纲是 mm/s，按自重和时长归一。cycles.csv 中 mean_slip_mm_s 为以实际法向冲量为分母的压力加权平均滑速。

### 校正与原始记录的对应关系

冻结的 report.py 生成的是任务结束瞬间的初稿。单独运行它会重写最终报告和部分表图，需要再执行 acceptance/finalize.py --plots 才能恢复验收版。原始回执、求解日志及输入保持不动。

- 减步日志的四位步号没有前置空格。原始回执 internal_steps 及完整场原附带的 steps 只解析到 999。评分表的 reported_in_receipt 保留原值，internal_steps 及压缩轨迹的 steps 采用复核后的 1921。第 1920 步到 0.96 s，第 1921 步到 0.9605 s，评分读 0.96 s 的最后输出帧。
- 双芯与三芯 R/P 的 Y 坐标差一个浮点间隔，刻度一致。仅在其余输入逐项完全一致、Y 在同一实际刻度且相差不超过一个浮点间隔时按相同输入标零。差值表的 raw_d0、raw_dt、raw_dh 保留原始减法结果。
- 真实计时、失败及启动次数以 results/attempts/ 和 ledger.jsonl 为准，数值核对读 verification.json。运行验收脚本不会启动新的前向作业。

## 断点恢复

```powershell
& .\status.ps1
Get-Process -Name 'comsolbatch','comsolcompile' -ErrorAction SilentlyContinue
& $py -B run.py recover
```

仅在原调度器已退出、核对本轮本地 PID 和对应作业也都退出后执行恢复。不要结束其他实验进程。恢复先核对协议、源文件、原生日志、回执和输入，再从屏障重放。已有可信终态的槽位不会重算。上次启动未确认耗时的按全部预留扣费。缺一端整轮跳过，失败无分。预算计入第一笔尝试，禁止删除账本、补跑赢家或强制放行失败控制。

## 在独立新目录建立以后的全新复现

以下说明供以后单独获准的新批次使用，不能叠加在本轮。先进入上述项目目录并设置同样的变量。复制源文件到不存在的目录，以避免继承任何实验历史。预先备好同版 Python 依赖及可用 COMSOL 许可。不同机器可替换变量路径。每次早停和技术中断均应随对应批次留下。

```powershell
$fresh = 'D:\workplace\MAG004V3-new-campaign'
if (Test-Path -LiteralPath $fresh) { throw 'Choose an empty, new campaign path' }
New-Item -ItemType Directory -Path $fresh
Get-ChildItem -File | Where-Object { $_.Extension -in '.py','.java','.json','.ps1' -or $_.Name -in 'METHOD.md','PLAN.md','MATERIALS.md','REPRODUCE.md' } | Copy-Item -Destination $fresh
Set-Location -LiteralPath $fresh
& $py -B test_offline.py
& $py -B native.py setup
& $py -B run.py full
```

逐段执行时，用以下命令取代最后一行。每次运行前检查上一命令成功。第一次调度先做三个物理检查、P1 只读重开，随后冻结源文件和方向、再做五个 B 和 P4。train 会在投影锁定后暂停，full 续做独立复评及预算允许的检查。新批次会产生独立的计时估算与预算决策。

```powershell
& $py -B run.py baseline
& $py -B run.py train
& $py -B run.py full
```

如未来只需单例重建，在另一个全新目录完成 test_offline 和 native setup 后，以如下命令取代整批调度。该命令启动单例真实求解，在已有本轮协议或任何前向的目录会拒绝执行。

```powershell
& $py -B rebuild.py new-case 'D:\workplace\comsol-public\experiments\TASK-MAG-CORE-CODESIGN-004-V3\results\attempts\008-CTRL-P3.json'
```
