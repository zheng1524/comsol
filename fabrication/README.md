# 从材料标签导出名义打印几何

样例采用 002 低摩擦粗空间组的最佳设计 `a57546ab4f6ae46f`，输入为未变形材料标签。晶格边长 1 mm，二维平面为 XY，沿 Z 等厚拉伸 3 mm。成品名义外接尺寸为 **24 × 7 × 3 mm**，设计域高度为 8 mm。电池与 PCB 是嵌件，图中保留名义贯穿孔。[原始候选](../experiments/TASK-MAG-DISTRIBUTION-CRAWLING-PILOT-002/results/review/a57546ab4f6ae46f-low-primary.json) · [尺寸与磁化方向图](exports/a57546ab4f6ae46f/layout.svg)

| 交付 | 打开方式与含义 |
|---|---|
| [材料装配 3MF](exports/a57546ab4f6ae46f/materials.3mf) | 单个毫米制装配，六个共坐标部件。软材 174 mm³，两种参考磁化方向的磁材合计 96 mm³（+X 为 30、−X 为 66）。分色与名称用于工艺标记 |
| [整体外形及孔位 STL](exports/a57546ab4f6ae46f/body_fit.stl) | 单材料尺寸样件，体积 270 mm³。以毫米导入；Z=0 面放在打印平台。电池孔 3×2×3 mm，PCB 孔 2×1×3 mm |
| [分件 STL 与文件清单](exports/a57546ab4f6ae46f/) | 两个软材连通块、四个磁材连通块。需要保留材料区时，按一个多零件对象导入这些 STL，保持相对位置；整体尺寸样件单独使用 |
| [切片检查](exports/a57546ab4f6ae46f/slices.json) · [输入与校验和](exports/a57546ab4f6ae46f/manifest.json) | lib3mf 严格回读、闭合与有向体积检查。单独解析 3MF 装配坐标，逐三角形对照 STL。独立切片器对七个 STL 均生成了 15 层，层高 0.2 mm，每层轮廓面积与各格的占据状态均与原标签匹配 |

**已知边界。** Slic3r 1.3.0 直接打开这个多部件 3MF 时没有生成截面，其 STL 路径已实际验证。本机也装有 PreForm 3.65.2；本轮未在 PreForm 或实体打印机上实测。Formlabs 的格式支持可查官方文档。[PreForm 导入说明](https://developer.formlabs.com/core-concepts/model/) · [3MF Core 规范](https://3mf.io/spec/)

**从几何到功能样件。** 当前孔位为零名义间隙，软件未加入公差、封盖、装配锁止、收缩或胶层。最小独立磁区为 1×1×3 mm。需按设备、材料和嵌件选择多材料打印或分件成型路线，并实测孔位及材料界面。文件中的 +X/−X 表示原模型参考磁化方向；获得相应剩磁还需实际材料和磁化工序。0.2 mm 是本轮截面核验设置。

## 本机复现

在仓库根目录 PowerShell 中运行。使用既有爬行环境的 Python 路径赋给 `$py`；本机命令如下所用的相对布局与实验完成时一致。导出只需该环境已有的 NumPy 和可选几何依赖 lib3mf 2.5.0。几何脚本在发布前还试过正式搜索中全部 8 个不同的合格设计，并验证篡改标签、相体积或模块位置会被拒绝。

```powershell
$py = '..\crawl002-env\Scripts\python.exe'
$exp = 'experiments/TASK-MAG-DISTRIBUTION-CRAWLING-PILOT-002'
$rec = "$exp/results/review/a57546ab4f6ae46f-low-primary.json"
& $py -m pip install --no-deps -r tools/requirements-print.txt
& $py tools/print_geometry.py $rec --config "$exp/config.json"
```

默认输出按设计哈希保存在 `fabrication/exports` 中。重跑相同输入会检查已有文件并复用。源代码、几何配置或既有输出发生变化时，程序会提示核对；用 `--out` 可以有意保留另一个版本。更换候选只需换记录路径。

独立切片验证使用同一份本机用户级 Slic3r 1.3.0 x64（便携包解压约 95.6 MiB）。可执行文件位于下面的固定位置。其他机器可从发布页选取同版本 Windows 64-bit ZIP，将 `$slicer` 指向 `Slic3r-console.exe`。本机下载的压缩包 SHA-256 为 `58f08c9c6910f1161409330bccec2d5ad36d7c142dd99e14034b5a9fb603e7c0`。[Slic3r 官方发布](https://github.com/slic3r/Slic3r/releases/tag/1.3.0)

```powershell
$slicer = Join-Path $env:LOCALAPPDATA 'MagneticCrawling/tools/Slic3r-1.3.0/Slic3r-console.exe'
$model = 'fabrication/exports/a57546ab4f6ae46f'
& $py tools/check_print_slices.py $rec --config "$exp/config.json" --model $model --slicer $slicer --report "$model/slices.json"
```
