# 复核、恢复及独立复算

从本分支的 experiments/MAG-013 目录运行。环境为 Windows、PowerShell 7、Python 3.13、NumPy、SciPy、Numba、Pillow、matplotlib 和 contourpy。中文图默认使用微软雅黑，可用 MAG_FONT 和 MAG_FONT_BOLD 指定字体文件。复现主机的 Python 路径如下。

~~~powershell
$env:PYTHONUTF8='1'
$env:PYTHONPATH='D:\workplace\crawl005-deps'
$py='D:\workplace\crawl002-env\Scripts\python.exe'
& $py verify.py
& $py restart.py --inspect 3163_019
~~~

核对前台检查点可用 verify.py front。独立交接进程通过 restart.initialize(构型编号) 直接建立包含原材料场、刚件与物理参数的网格，不依赖读入全精度轨迹。推荐件见 next_start/selection.json。继续更新先从静止重建正算缓存，再重求四项梯度。完整复算用 pwsh -File .\replay.ps1，在 local 下新建独立目录和独立账本，不覆盖已审计结果，也不发布。已完成本轮时无需再做完整复算。

## 原计算机上的队列操作

~~~powershell
Get-Content .\local\status.json
Get-Content .\study\budget.json
Get-ChildItem .\local\queue-*.log | Sort-Object LastWriteTime | Select-Object -Last 1 | Get-Content -Tail 12
~~~

仅当需要停止后台进程时才执行以下命令。

~~~powershell
$run=Get-Content -Raw .\local\process.json | ConvertFrom-Json
if (-not $run.exit) {
    $owned=Get-CimInstance Win32_Process -Filter "ProcessId=$($run.pid)"
    if ($owned.CommandLine -like '*worker.py resume publish*') {Stop-Process -Id $run.pid}
}
~~~

确认进程已退出，且仍有未完成项目时，使用以下命令恢复。

~~~powershell
pwsh -NoProfile -File .\start.ps1
~~~

start.ps1 依赖原机 local 中的缓存和身份记录，独立窗口运行，每次启动分别写出日志和错误文件。进程锁防止重复执行，单个账本在启动前原子预留，最多两个并发。按完整网格 1536 × 40000 步折算，反传含重放，单列 R。每周期存一次正反算断点。异常时保守保留已完成段和可能丢失的一段费用，若预算不足则停止。不随意清空账本。自动发布失败时，核对工作树后在实验目录执行 pwsh -NoProfile -File .\publish.ps1 final。

Git 仅收录本轮报告、代码、参数、轻量轨迹、设计材料及判据。全精度状态、反传场、进程锁、日志和 JIT 缓存均在 local 下。study/design 中的非微扰试更保存相对父件的精确浮点替换，正负微扰按已登记的系数重建。独立重启包额外保存完整实材料场。
