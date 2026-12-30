# 019 系列的形态梯度与运动验证

本组图只引用原均匀圆场下的自研正算。23.717 mT，周期 120 ms，ABS 摩擦系数 0.52。磁场从第 2 周期末开始渐增，前 2 个准备周期不计入六周期总位移。净步长取第 4 到第 8 周期边界间全质量质心的 X 位移除以 4。

[图 1 高清 PNG](figures/01_morphology.png) · [可编辑 SVG](figures/01_morphology.svg) · [PDF](figures/01_morphology.pdf)

![外形演化](figures/01_morphology.png)

O、A 恢复自 MAG-013 的原始材料场，P、Q 来自 MAG-014，F 在 A 上应用归档增量。对三层材料分别核对原始数组的 SHA-256。上排显示共同倍率下的三维正投影，外壳透视显示刚件与磁芯。下排从下方观察。每个体素划为六个四面体，按原插值取零面。对旧面三角形重心，使用 014 的分片梯度迭代投影到新面，朝外为正。以 asinh(5u/L) / asinh(5) 对称分级，L 为图示色标最大值。局部值在色标端点截断，几何不放大。三表面采样峰值见[原始数据汇总](results/history.csv)。

[图 2 高清 PNG](figures/02_travel.png) · [可编辑 SVG](figures/02_travel.svg) · [PDF](figures/02_travel.pdf)

![质心轨迹](figures/02_travel.png)

O → A → P → Q 的六周期增量为 4.186、0.736、0.805 mm。合计多走 5.727 mm。六周期总量与末四周期的平均值使用不同窗口。

[图 3 高清 PNG](figures/03_directions.png) · [可编辑 SVG](figures/03_directions.svg) · [PDF](figures/03_directions.pdf)

![改形方向与结果](figures/03_directions.png)

A → F 与 A → P 是同亲本的第一次更新，Q 是 P 的下一次更新。原三表面均方根值与更新方向夹角可查 [014 原记录](../MAG-014/study/trials.csv)。横漂均方值是旧任务的风险分数。本轮新实验的横向目标改用带符号位移。旧的弱承载改善受取样时刻影响，详见[密集复核](../MAG-017E-two-chains/diagnosis/README.md)。历史 COMSOL 只核对了 O → A 的正增益方向，增量为 +0.08984 mm/周期，仅为自研的 10.4%。[配对记录](../MAG-014/study/comsol/decision.json)不支持把这三张图当作 COMSOL 或实测结果。

## 重绘

在此目录运行 `python -B history.py shape` 和 `python -B history.py`。依赖 NumPy、SciPy、Numba、Matplotlib、中文字体。原始输入为本分支继承的 013、014 材料、017E/diagnosis 的 U120R 逐帧数据、017E 的四面体表面与深度栅格算法。图中的颜色带转换为封闭矢量路径，SVG 保留文本标签，PDF 嵌入字体。
