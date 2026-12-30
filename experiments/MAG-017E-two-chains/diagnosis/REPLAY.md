# 复核与复算

## 直接复核现有结果

在本实验目录 `experiments/MAG-017E-two-chains` 内运行以下命令。第一条只需要 NumPy。第二条需要 Matplotlib，中文字体优先用微软雅黑。两条都不启动求解器。

```powershell
python -B diagnosis/analyse.py
python -B diagnosis/plot.py
```

[检查汇总](checks.json)包括复算误差、样本数和显式求解耗时。各案计时为系统墙钟差，多线程重叠且可能包含系统暂停时间。不要相加当成实验总时长。用 [输入摘要](inputs/) 和 [各案记录](runs/) 中的网格、物理实现和轨迹摘要核对版本。逐案含 321 或 401 个质心点，末帧无后继步，力列留空。[独立复算程序](analyse.py)逐帧重建位移、正反行程、各分段和三个风险，重新读取 017B 的 NPZ 和 017E 的 CSV，检查两次 COMSOL 的设计、材料、网格及两芯磁化向量。

[密集复核](dense/)每件保存驱动 6 周期全部 30,000 个支持力读数。最后 20,000 个用于原评分窗。每隔 125 点抽取一次，偏移从 0 到 124。对每个偏移的 160 个时刻取平均。125 个结果平均后严格还原全步分数。另给出[固定起点的间隔扫描](readout_intervals.csv)。这里改变的是输出取样，所有解均采用同一个 0.024 ms 求解步长。没有做时间积分步长或网格收敛研究。

## 需要从头做正算时

先在独立工作副本中准备两个历史版本的实验目录。MAG-017A 和 MAG-017D 的冻结实现已在当前分支。原始来源为 [013](https://github.com/zheng1524/comsol/tree/c95e70d1b566f0f7c8f65a7567ec7f336b5f474a/experiments/MAG-013) 和 [014](https://github.com/zheng1524/comsol/tree/2b73e5b7231bf7b3b395f6b1d829be05c3f626e4/experiments/MAG-014)。将 `DIAG13` 与 `DIAG14` 两个环境变量分别设为这两个目录的绝对路径。B1 用 014 的完整材料快照，019 A 的轨迹用 013 存档，两者均已逐字节核对。本次使用 Python 3.13.12、NumPy 2.5.5、SciPy 1.18.1、Numba 0.68.1、psutil 6.1.1 和 Matplotlib 3.11.2。

```powershell
$env:MAG017D_ROOT = (Resolve-Path '../MAG-017D-stability/repro').Path
python -B diagnosis/prepare.py 014 A P Q O B F
python -B diagnosis/prepare.py 017A C0 B0 H0 H2 C7
python -B diagnosis/validate_load.py
```

`prepare.py` 核对三层材料、刚体和角度。`kernel.py` 在忽略目录 `local/drivecheck` 生成临时求解模块，保持归档源文件不变。均匀场沿用原应力，球磁场在变形单元中心计算磁场及空间导数，按离散磁势能加入平移力，电池磁响应在刚体中心计算。[磁载检查](load_check.json)以 017D 的 SI 公式为独立参照，检查 B、空间导数、两磁芯单元 288 个自由度的磁虚功以及旋向。检查不覆盖实物标定或全部刚体模型误差。

默认复用已经保存且通过摘要检查的结果。真正重跑前，**只在全新独立副本中**把 `diagnosis/runs`、`diagnosis/traces` 和 `diagnosis/dense` 三个目录另存到副本外，再执行以下命令。首个批次之前不要留下旧的 `local/drivecheck/t0`。每个批次检查 80 分钟时限。首次运行会有编译耗时。

```powershell
$cases = (Import-Csv diagnosis/outcomes.csv) | ForEach-Object { "$($_.name)-$($_.drive)" }
$more = Get-Content diagnosis/followup.json -Raw | ConvertFrom-Json
$initial = $cases | Where-Object { $_ -notin $more.cases }
$extra = $more.cases
python -B diagnosis/experiment.py 4 @initial
python -B diagnosis/dense.py
python -B diagnosis/experiment.py 4 @extra
python -B diagnosis/analyse.py
python -B diagnosis/plot.py
```

总共 46 个独立工况，加两个仅提高记录密度的重复。每案 8 个周期，前 2 个周期用于准备，驱动从 2T 起算。`S6_mm` 为六周期总量，`D4_mm` 为末四周期总量除以 4。`phases4` 在最后四周期内按每四分之一周期统计净位移并取周期均值，分界不落在 3 ms 网格上时线性插值。启动方式不同的第一相位方向不同，跨启动组请比较整周期结果。

[结果表](outcomes.csv)中 `peak4` 与 `low_support4` 为末四周期每 3 ms 读数，`peak_load` 与 `min_load` 为六周期每一步的极值。`weak2` 用原 3 ms 末四周期读数，`weak6_full` 用六周期全部时间步，不能相互替代。`flags` 检查单元行列式、穿入、连接、正置、偏转、侧向位移和平均承载的基本数值范围。它不执行 017E 的全部资格审查。`friction_work` 为旧求解器累计量，未用于本轮结论。
