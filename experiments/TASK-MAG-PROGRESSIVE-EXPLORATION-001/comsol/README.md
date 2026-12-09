# COMSOL 梁方程核验

COMSOL Multiphysics 6.1.0.252，Windows，Java 单线程批处理。用系数型 PDE 在材料界面分段建网，求不可伸长梁的切向角，再积分得到端高。均匀基线、直接 8 维与渐进组各取一个设计，分别求 0、10、20、30、40 mT 下的含重力平衡。逐点对照和分项计时见 [tips.csv](tips.csv) 与 [cost.csv](cost.csv)。

15 个端高与 Python 96 单元结果的最大绝对差为 0.5832 µm。各次编译、冷启动、求解至保存共 36.7–37.6 s，其中研究求解约 3.2 s。这项核验使用同一梁方程，材料行为和三维连续体仍待验证。

原生二维 Beam 在千分之一重力与磁载、几何线性下得到无场端高 −13.15130 µm、有场端高 +20.26951 µm。全载大转角基线在 615 自由度的分段网格、分步加载和 123 自由度的单边简化网格上均未收敛。相应建模及诊断程序一并提供。[小载荷输入](SmallLoadBeam.java) · [全载输入](UniformBeam.java) · [单边诊断](SingleEdgeBeam.java)

从本实验目录执行下列命令。将环境变量 COMSOL_ROOT 设为本机包含 bin/win64 的 Multiphysics 安装目录。批处理会在 comsol 目录生成日志和可打开的 MPH 模型。

```powershell
& .\.venv\Scripts\python.exe comsol\prepare.py
& .\.venv\Scripts\python.exe comsol\weak.py
foreach ($case in @("WeakUniformBeam","WeakDirectBeam","WeakProgressiveBeam")) {
    & .\comsol\probe.ps1 -Root $env:COMSOL_ROOT -Name $case -Suffix _repro
    if ($LASTEXITCODE -ne 0) { throw "COMSOL failed for $case" }
}
& .\.venv\Scripts\python.exe comsol\compare_tips.py --suffix _repro
```
