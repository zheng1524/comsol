# 复现命令

从本实验目录执行。测试机为 Windows x64、Python 3.13.12、Ryzen 7 6800H、约 15.2 GiB 物理内存。环境、全套依赖和 SI 制输入分别见 [环境记录](sources.txt)、[锁定版本](requirements.txt) 和 [模型配置](config.json)。

```powershell
python -m venv .venv
.\.venv\Scripts\python.exe -m pip install -r requirements.txt
$py = '.\.venv\Scripts\python.exe'
$env:OMP_NUM_THREADS = '1'
$env:OPENBLAS_NUM_THREADS = '1'
& $py quick.py replay/quick.json
& $py preflight.py replay
& $py diagnostics.py replay
& $py render.py replay
& $py compare.py replay replay/search --suite viscous_third --quotas 8 4 12 --run
foreach ($method in 'C','D','P') {
  & $py compare.py replay replay/search --suite viscous_third --env low --group $method --quotas 4 4 8 --run
}
& $py finalists.py replay/search replay/review --workers 3
& $py analyze.py replay
& $py gait.py replay --extract
```

快速复现一条实际计分记录可运行 `python preflight.py replay-one visc_finer`。全套预检包括高场失败和候选级数值复核。正式各组使用上面的同一入口，实测按组并行，每组独占一个 Python 进程并使用一个求解线程。按顺序复现时墙钟时间会变化。默认绘图软件为 Matplotlib 与 Pillow。场图和动画已有保存的采样数据时，可直接运行 `python render.py results` 和 `python gait.py results`。

主输入坐标依次是占据和磁相各三个粗系数、四个模块位置、两相各四个水平差值、两相各八个竖直差值。新增差值置零可精确继承设计。材料打分包含预设光滑拱形的偏置，优化的可达形状受此先验和连通性约束限制。解码实体、模块位置、设计哈希和每次提交的实际步长保存在相应 JSON 或 JSONL 中。沉降预热后比较每周期末的总质量质心。相同实体允许独立重复求解，只有最终交叉复评按实体与工况去重。批处理中断可用原命令在同目录续跑。正式搜索按 seed 重放 ask/tell 并核对已有行，单个未完求解从初态重新开始。采用完整新目录可从头复算。

原始轨迹 NPZ 含采样时刻的粒子位置（mm）、质量（kg）、相标签、地面冲量（N·s）、外场（T）和整机质心。预检与独立复评的全粒子逐帧文件保存在本机。正式搜索保存每个提交的参数、实体标签与评价记录，可用同一前向入口复算轨迹。公共分支包含高场失败和两次时间步对照的原始轨迹，以及从正式复评提取的动画采样。浮点坐标保存为 float32，求解和计分使用 float64。
