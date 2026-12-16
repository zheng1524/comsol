# COMSOL 实验与数值核验

本仓库记录磁驱软结构的数值实验，随各轮实验发布可核查的结果、模型输入与复现代码。

继续 002 时可查[项目工作约定讨论稿](docs/PROJECT_WORKFLOW_PROPOSAL.md)，按本次变更选择需复核的步骤。已有候选可直接使用[打印几何转换程序与验证样件](fabrication/README.md)。

| 实验 | 主要结果 | 资料 |
|---|---|---|
| MAG 003 · 带载磁驱软体的函数演化与试制 | 三配对种子、双地面联合优化。B 方案在 0.25 mm 有限元网格上连续十周期前进 4.55 / 6.39 mm。已验证两套打印几何及工装切片，未做实物试验。 | [结果与复算](experiments/MAG-003/README.md) · [离线交互报告](experiments/MAG-003/output/MAG003.html) · [试制说明](experiments/MAG-003/output/试制说明.md) |
| TASK-MAG-DISTRIBUTION-CRAWLING-PILOT-002 · 带载磁驱爬行 | 二维硬磁连续体按质心逐周期位移评价，两种摩擦地面共享驱动，独立比较粗空间、直接细空间与渐进搜索。 | [本轮实测结果与复现](experiments/TASK-MAG-DISTRIBUTION-CRAWLING-PILOT-002/README.md) |
| 三维磁场–结构耦合与候选评价 | 永磁体吸引夹持铁板。三个板厚独立求解后，评价器提出第四个候选并交回 COMSOL 实算。四例最大上抬 1.137–1.433 mm，磁力与支反力的相对差均低于 0.10%。 | [中文结果、场图与复现](experiments/TASK-MAG-PROGRESSIVE-EXPLORATION-001/coupled3d/plate/README.md) |
| TASK-MAG-PROGRESSIVE-EXPLORATION-001 · 固定磁材与被动负载的渐进参数优化 | 40 mm 磁驱软梁中，渐进组达到中等端高所需评价次数较少，直接 8 维组更早达到较高端高。3 个设计、5 个场强的 COMSOL 一维梁方程核验与 Python 主网格端高最大相差 0.5832 µm。 | [中文报告](experiments/TASK-MAG-PROGRESSIVE-EXPLORATION-001/REPORT.md) · [数据、代码与复现](experiments/TASK-MAG-PROGRESSIVE-EXPLORATION-001/README.md) |
