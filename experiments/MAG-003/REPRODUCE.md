# 本地复现与文件索引

## 环境和代码来源

2026-12-13，Windows 11，Ryzen 7 6800H，8 核 16 线程，约 16 GB 内存。计算用已有隔离环境 crawl002-env，Python 3.13.12、Numba 0.68.1、NumPy 2.5.5、SciPy 1.18.1、cma 4.6.0，六个单线程进程按种子轮转。未使用显卡或 COMSOL 做三维运动计算。几何用 lib3mf 2.5.0、Slic3r 1.3.0，ezdxf 1.4.5 和 typing_extensions 4.16.0 加在本次 tmp/vendor。绘图用 Matplotlib、Pillow、微软雅黑，A4 PDF 使用本机自带运行时的 ReportLab 4.4.9 与 pypdf 6.21.4。完整包内含必要的旧版求解器与几何工具，依赖由 requirements.txt 引入。压缩包内保留相对位置。

本地分支 experiment/evolving-fields-003，起点 13f1a24。新编 003 的函数、投影、有限元、搜索、复评和图形。审计与主核提交 965e91b。旧版 002 只读作配置与独立 MPM 复算，tools 下两个脚本负责名义网格和独立切片。延续使用已经核验过的接口。没有变更旧试验，没有发布到远端。

## 已执行的入口

工作目录为 experiments/MAG-003。Windows PowerShell 示例，已有本地环境可直接运行快速检查。

```powershell
$py = 'D:\workplace\crawl002-env\Scripts\python.exe'
$env:PYTHONUTF8 = '1'
& $py verify.py --quick
```

快速检查会重算小例，重解码全部 1,152 个提交，核对签名、计分、制造文件摘要和 GIF 帧数。若要在另一台 Windows 机器上重建完整环境，可在解压目录创建独立 Python 3.13 环境，再将 $py 指向对应解释器。

```powershell
py -3.13 -m venv .venv
$py = '.\.venv\Scripts\python.exe'
& $py -m pip install -r requirements.txt
```

正式入口如下。已有搜索日志时按历史输入重放，检测配置差异，复评会跳过已完成项。原始日志需要保留。全新重算请在独立的解压副本中先把 data 和 output 各自改名留存，再新建空 data 目录。不要把重放耗时当作初次搜索时间。历史标签迁移试算与 19 号额外检查在首次执行时以命令行 Python 运行，已合并成 extend_checks.py 供复现。

```powershell
& $py preflight.py
& $py diagnose.py
& $py extend_checks.py
& $py -u search.py 2>&1 | Tee-Object -FilePath data/search_time.txt
& $py -u review.py
& $py crosscheck.py
& $py reserve.py
& $py intervene.py
& $py stress_test.py
& $py confirm.py
```

清洁重算时先复核 [19 号预检](data/pilot_checks.jsonl) 再开始搜索。本次六组同配额，耗时见 [种子完成时间](data/search_time.txt)。附加干预、摩擦扫描、旧版复算和 B 的十周期细网格用于解释，不回填搜索。计时为本机观测，线程调度、数值库和硬件差别可能影响浮点排序。复评按工况名续跑，在修改模型后应使用全新结果目录。

## 制造与作图

Slic3r 可从[版本发布页](https://github.com/slic3r/Slic3r/releases/tag/1.3.0)取得。默认路径取本机已有安装。非默认安装把 SLIC3R 环境变量指向 Slic3r-console.exe。选择打印导出时使用未变形标签，不读取动画帧。

```powershell
$env:SLIC3R = Join-Path $env:LOCALAPPDATA 'MagneticCrawling/tools/Slic3r-1.3.0/Slic3r-console.exe'
& $py fabricate.py
& $py fabricate.py --reserve
& $py drawing.py
& $py drawing.py --reserve
& $py plots.py
& $py motion.py
& $py outcomes.py
& $py viewer.py
& $py verify.py --control
& $py package.py
```

本机单独运行 drawing.py 的解释器为 Codex 自带的 Python。PDF 以 A4 横向输出，已逐页用 pdftoppm 渲染检查。HTML 内嵌节点坐标与图，浏览器直接打开即可。最终校验在设备与软件版本相符的前提下复算原标签签名和体积。DXF 和 3MF 可能含生成时间或内部标识，判断几何应看有向体积、轮廓、层面积与相对位置。

## 证据定位

- [设计审计](AUDIT.md)、[配置](config.json)、[冻结条件](FROZEN.md)、[计算方法](METHOD.md)。
- [搜索原始 JSONL](data/search)、[首达次数与时间](data/groups.csv)、[非搜索逐周期汇总](data/nonsearch.csv)、[复评与失败记录](data/review)、[调用与时间步](data/cost.json)。
- [详细运动轨迹](data/tracks) 按标签散列前 12 位和地面命名。每份 NPZ 含 217 帧，xy_mm 为节点坐标，cells 为材料四边形，kind 为标签，magnetic 为参考磁化，mass_kg 为集中质量，impulse_Ns 为每帧间隔的节点冲量，field_T 为施加场，t0 为计分起点。front 和 arch_mm 为支撑占比与拱高。
- [A4 图](output/pdf) 和 [试制说明](output/试制说明.md)。B 的几何目录名 reserve 保留追加复评来源。A 的目录名 print 指预定优选。两者都可做尺寸试样。
