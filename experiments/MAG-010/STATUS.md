# MAG-010 运行与恢复记录

实验结果提交为 [917c3b636fa93a0b1361f203991141342070f0f6](https://github.com/zheng1524/comsol/commit/917c3b636fa93a0b1361f203991141342070f0f6)。提交前将 Git 暂存区内的 MAG-009-V2 与 MAG-010 单独导出，在无检查点的目录执行 `verify.py`，离线验收、脚本语法与文档本地链接均通过。复核日志在 `local/export_verify.log`。后续记录提交只更新本页。

**已完成。** 2026-12-22（UTC+8），全部求解和几何审计进程已退出。三件完整 COMSOL 正算、两对扰动、减半时间步检查、四组各四次等价更新、22 件独立实体复核以及图表核验均完成。没有待启动或仍在运行的计算。B 在两个起点均落后，按任务书不新增加密配对。

- 输入提交为 [d0b4d15](https://github.com/zheng1524/comsol/commit/d0b4d15b9bbfe8e95e3abaf5a3cb87bbc8e6c3b1)。分支为 `experiment/time-decomposition-010`。本地实验目录为 `D:\workplace\time-decomposition-010\experiments\MAG-010`。
- [任务书](TASK_MAG_010_TIME_DECOMPOSITION.md) SHA-256 为 `013bdd51de487ada0daa5236535e8d57a512123e122331615604ad8edb5af560`。分组、窗口、更新和验收办法见 [方法](METHOD.md)、[判据](study/pair_plan.json) 和 [冻结设置](rule.json)。
- [结果索引](README.md) · [最佳构型](study/selected.json) · [独立求解](study/comparison.json) · [16 次更新](study/updates.csv) · [开销](study/budget.json)

## 作业及日志

PID 为当时启动的 Windows 进程号，完成后可能被系统复用。表中日志位于本地 `local/`，后台 Python 同名 `.err` 为标准错误。表内省略 Python 可执行文件前缀。COMSOL 的日志和 MPH 在 `local/study/<算例>/`，特别是 `batch.log`、`compile.log`。子进程号、源文件摘要及时间保存在 [fem](study/fem/) 下的 JSON。完整检查点在 `local/study/*.npz`，旧检查点保留在原 009 工作树。仓库仅含轻量数据。

| 命令 | 启动 PID | 日志 | 最终状态 |
|---|---:|---|---|
| comsolcompile / comsolbatch Check3D | 前台 | probe/batch.log | 01:42 完成，确认三维网格和三个场变量 |
| phase.py | 32192 | phase.log | 01:45 两次独立反传完成 |
| batch.py check01 | 1332 | pilot.log | 01:46 编译失败，未积分 |
| batch.py check02 | 34376 | pilot2.log | 01:48 通过 2.25T 检查，批处理 PID 240 |
| halftime.py | 15604 | halfdt.log | 01:54 完成 80,000 步及两次反传 |
| bearing.py | 23348 | bearing.log | 01:47 完成三件局部支承映射 |
| propose.py | 6752 | forecasts.log | 01:49:02 固定预测 |
| batch.py pair | 25868 | comsol.log | 01:53、01:58 完成 U0_0、U0_3，批处理 PID 29860、18340 |
| test_pairs.py | 31476 | pairs.log | 01:49:29 开始，01:50:53 四条轨迹完成 |
| gate.py | 前台 | study/gate.json 位于实验目录 | 01:54:24 通过双芯定位，01:55:05 冻结设计依据 |
| search10.py | 29672 | arms.log | 01:55:59 启动。三组完成，H12p A 第四步曲面求解中断，原调度器最终报告组别不全 |
| batch.py half | 14552 | reserve.log | 02:04:47 完成 U0_3 半步，批处理 PID 30892 |
| independent.py --follow | 30596 | solids.log | 02:09:38 完成最后一件并退出 |
| search10.py H12p A | 30480 | recovery.log | 02:08:13 恢复第四步并通过验收 |
| search10.py、dense.py | 前台 | study/selected.json、study/dense.json 位于实验目录 | 02:09:32 合并四组缓存，02:09:34 确认无需加密 |
| animate.py、animate.py arms | 29476、33060 | movies.log、arm_movie.log | 两张 81 帧动画完成 |
| compare.py、attribution.py、ledger.py、verify.py | 前台 | compare.log、attribution.log、ledger.log、verify.log | 全部完成，离线核验通过 |

**已处理的两项失败。** 试编译时编译器不支持菱形泛型和方法引用，换为显式泛型与循环。`check01.json` 保留失败状态，`check02.json` 为成功记录。H12p A 第四步在形成临时约束面时，原 18 次迭代后的残差约 9 × 10⁻¹⁰，仍高于 3 × 10⁻¹¹。只把临时约束面求解的迭代上限提高到 60，两组共用，实际用 21 次。回缩、制造证书和最终检查仍用 009 原函数。原梯度已算完，恢复时只读取它一次，按原回缩序列缩到 1/8 才通过，没有额外反传或候选正算。详见 [H12p_A4](study/updates/H12p_A4.json) 中的 `active` 和 `cutting_extensions`。原调度器退出后由缓存汇总，`selected.json` 的起止时刻是该次汇总时间。

## 计算账本

按同机 009 标准正算中位数 29.56 秒加含重放反传中位数 101.58 秒折算，每个名额约 131.14 秒。两初形共享基准，每组固定四个名额。重用部分仍按完整名额计费，表内秒数仅计新积分。各作业并发，耗时为各项计时之和。

| 组别 | 名额 | 复用正算 / 反传 | 新正算秒 | 新反传秒 | 已记录的投影秒 | 验收拒绝 |
|---|---:|---:|---:|---:|---:|---:|
| U0 A | 4 | 3 / 3 | 39.73 | 143.16 | 33.86 | 0 |
| U0 B | 4 | 0 / 1 | 154.91 | 428.03 | 35.48 | 0 |
| H12p A | 4 | 1 / 1 | 119.45 | 445.96 | 51.80 | 0 |
| H12p B | 4 | 0 / 0 | 151.69 | 572.75 | 57.63 | 0 |

- A 复用 009 的 U0 前三步和 H12p 第一步，原反传、正算时长逐行保留。U0 B 第一步复用公共分量，线性合成加权方向，扣一次反传。其余 B 每步使用单次加权伴随。没有 B 专用试探。H12p A 第四步的恢复计入本轮一次新反传。投影列只含新成功提议的计时，首次中断的几何尝试未单独计秒，未占用额外动力学名额。新实体独立检查累计 140.52 秒。
- 公共核验复用两初形、U0 重复、既有加密、四对已有微扰和 U0 总梯度。新增两对扰动正算 163.62 秒、半时间步基准 105.40 秒、标准及半时间步各两次分段反传合计 991.66 秒。已有完整检查点均可用，无需重建。
- 自研合计新增 17 次正算 720,000 步，734.79 秒。15 次反传，含 680,000 步重放和同量力重组，2581.56 秒。全部 CPU 双精度。COMSOL 另计，成功短算 84.15 秒，三件全算批处理分别 287.27、250.51、376.35 秒，编译及首次失败另见 [账本](study/budget.json)。

## 复核与恢复

Windows PowerShell 在实验目录运行。沿用 009 环境，本机 Python 3.13.12 和 [依赖版本](../MAG-009-V2/requirements.txt)，COMSOL 6.1 安装根目录可通过 `COMSOL_ROOT` 指定。字体默认为微软雅黑，可用 `MAG_FONT` 和 `MAG_FONT_BOLD` 指定字体文件。

```powershell
Set-Location -LiteralPath 'D:\workplace\time-decomposition-010\experiments\MAG-010'
$py = 'D:\workplace\crawl002-env\Scripts\python.exe'
$env:PYTHONUTF8 = '1'
$env:PYTHONPATH = 'D:\workplace\crawl005-deps'
$env:COMSOL_ROOT = 'D:\comsol\COMSOL61\Multiphysics'
& $py -u verify.py
```

[verify.py](verify.py) 使用已归档轨迹重建质量、质心、预测与验收结果，检查 COMSOL 积分、时间步、实体审计记录、图像和预算。无需 COMSOL 许可或本地检查点。只复核本轮时运行上述命令即可。每次恢复前先检查进程、最后一条日志、对应 JSON 状态以及输出文件，活动任务不重复启动。

```powershell
Get-Process -Name 'python','comsolbatch' -ErrorAction SilentlyContinue
Get-Content -LiteralPath 'local\arms.log' -Tail 8
Get-Content -LiteralPath 'study\selected.json' -Raw
Get-Content -LiteralPath 'local\verify.log' -Tail 6
```

独立完整复算用 `& $py -u reproduce.py`，按 [脚本顺序](reproduce.py) 写入 `replay/` 和 `local/replay/`，不会覆盖本轮 `study/`。这会重新使用许可进行 1 次成功短算和最多 3 次完整 COMSOL 积分。原检查点目录可用 `MAG009_CACHE` 指定，缺失时按需重建。不要将轻量节点轨迹用作完整反传检查点。以同一命令恢复复算，已完成的 COMSOL 记录、正算、反传、扰动预测和更新均可复用。若 COMSOL 记录显示中断或失败，先查看该算例的批处理日志与已用完整名额，脚本会阻止盲目重跑。

局部恢复可用 `& $py -u search10.py H12p A` 补完指定组，再执行 `& $py -u search10.py` 汇总。只有缺失的更新才会进入提议与验收。默认输出指向 `study/`，恢复独立复算时先将 `$env:MAG010_OUT = 'replay'`。复算入口把半时间步隔离在单独解释器。COMSOL 只在交叉验证阶段运行。
