# 复算与断点恢复

从分支 experiment/random-implicit-growth-011 的 experiments/MAG-011 运行。Python 3.13 与数值包版本见 [环境记录](study/environment.json)。不需要 COMSOL。绘图默认 Windows 微软雅黑，可通过 MAG_FONT 和 MAG_FONT_BOLD 指定支持中文的字体文件。本轮使用工作站已有解释器和依赖，未安装新工具。

## 离线复核

```powershell
$env:PYTHONUTF8 = '1'
$env:PYTHONPATH = 'D:\workplace\crawl005-deps'
$py = 'D:\workplace\crawl002-env\Scripts\python.exe'
& $py verify.py
```

无需重型检查点。核验种子和几何选择、磁角分层、账本、每条可读轨迹的质量与质心、续算前缀、分片和分段反力、周期前移与回退、设计不变量、预测分块、受检方向和图片解码。中断轨迹只查失败状态与预算，不外推。真实运动数据在 [tracks](study/tracks/)，标量在 [runs](study/runs/)。如要重制报告图，在另一个副本依次执行以下脚本。已存在的 GIF 与逐件变化图直接复用，删除副本中相应的图即可重画。

```powershell
& $py fig.py
& $py profiles.py
& $py survey.py
& $py movie.py original
& $py movie.py
& $py evolution.py
& $py motion.py
$phase = (Get-Content -Raw -Encoding utf8 study/status.json | ConvertFrom-Json).phase
& $py panels.py $phase
& $py verify.py
```

## 本机续跑

先看 STATUS.md 与 local/worker.log、local/worker.err。用下列命令检查实际工作进程和预留，工作进程存在时无需启动第二个。日志 PID 为启动器和实际 Python 进程时可能不同。Windows 文件锁跨进程排他，停止后自动释放。

```powershell
$job = Get-Content -Raw -Encoding utf8 local/study/implicit/worker.json | ConvertFrom-Json
Get-Process -Id $job.pid -ErrorAction SilentlyContinue
(Get-Content -Raw -Encoding utf8 study/budget.json | ConvertFrom-Json).items | Where-Object state -eq 'reserved'
Get-Content local/worker.log -Tail 12
```

仅在同一工作树、核对日志且上一个进程已经退出后恢复。环境变量同上，MAG011_OUT、MAG011_ORIGINAL 和 MAG011_EXPLICIT 保持未设置。

```powershell
Start-Process -FilePath $py -ArgumentList '-u worker.py publish' -WorkingDirectory (Get-Location).Path -WindowStyle Hidden -PassThru -RedirectStandardOutput (Join-Path (Get-Location).Path 'local/worker.log') -RedirectStandardError (Join-Path (Get-Location).Path 'local/worker.err')
```

后台只处理这批三芯剩余名额及可容纳的对照。前台检查已覆盖两条首步和一条局部更新。任务阶段写入 local/study/implicit/worker.json。进度与决策以临时文件替换方式原子保存。预算跨批共用，按参考网格大小及积分步数折算，伴随内置重放不重复计费。活动预留先占足成本。异常退出后若原 PID 已不存在，保留整笔扣费。再次启动复用已有设计、梯度和试件，正算可从每 2T 的同输入检查点续算，未完成的反传须重新预留，硬上限不足会停止。遇到差分、核验或发布错误即退出，详见本地错误日志。远端仅普通推送同名分支，不覆盖独立提交。已完成后再次唤醒只核验并同步。

## 独立复算

新检出不含本地检查点。重算用不同输出目录，复用种子，避免覆盖归档。以下为通过版路径，先按顺序复算原设置、再运行修正版。已隔离的显式高刚度失败和被停掉的开发版不重演，因此新账本与原账本有差别。用可用 Python 替换本机路径。只要本轮仍运行，不要并行发起另一轮。

```powershell
$env:MAG011_OUT='replay'
& $py seed.py
& $py select_shapes.py
$env:MAG011_ORIGINAL='1'
& $py pilot.py
& $py runs.py screen
Remove-Item Env:MAG011_ORIGINAL
& $py begin.py
& $py eligible.py
& $py qualify.py
& $py isolate.py forward
& $py after_trials.py
& $py restart.py reverse
& $py trajectory.py front
& $py panels.py front
```

以上只到首次接触更新。终态复算再依次运行 trajectory.py finish、panels.py final。最后按离线复核段重建其余图并运行 verify.py。复算不触发推送。接触状态可能对机器和数值版本敏感，若资格、方向或轨迹判断改变，应单独报告复算差异。
