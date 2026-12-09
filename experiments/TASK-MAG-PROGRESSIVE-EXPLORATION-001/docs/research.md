# 调研如何改变了实现

检索日期 2026-12-09。工作目录初始为空。用户指定的附件给出了背景论文题名，公开题名检索未确认其作者稿或官方代码。没有将检索到的其他磁驱机器人的数据当作该论文的数据。首轮使用公开硬磁梁理论和新建的受控基准。

| 实际阅读的来源与位置 | 借鉴 | 本次取舍、开销和待核验问题 |
|---|---|---|
| Anderson、Aftosmis，NASA 2015，progressive parameterization 及 §4.3 refinement trigger。[技术报告](https://www.nas.nasa.gov/assets/nas/pdf/papers/NAS_Technical_Report_NAS-2015-02.pdf) | 嵌套空间继承原形，粗层过度收敛会浪费预算。 | 梁长分区等分替换气动形状控制，首轮以固定配额测量等待细化的代价。斜率触发和伴随灵敏度未实施。 |
| Papenmeier 等，NeurIPS 2022，算法 1、§3.1–3.2，图 1。[论文](https://proceedings.neurips.cc/paper_files/paper/2022/file/4b7439a4ab0b8e4bcb4e2412c6a10a58-Paper-Conference.pdf) | 分拆随机嵌入的 bin 时可复制坐标保留已有点；局部区域可调整或重启。 | 本项目的零差值表达原几何；选择物理邻区，直接编码体积。没有移用随机嵌入的理论保证。 |
| BoTorch 0.17.2，BAxUS 官方示例的 increase_embedding_and_observations、升维触发和 trust region。[实现](https://botorch.org/docs/v0.17.2/tutorials/baxus) | 旧输入显式换坐标，在新维度用全部有效观测重建代理。 | 新维试探各 4 次，全部计费；全局候选始终保留。未运行原 BAxUS 性能基准。 |
| Yan、Abbasi、Reis，§3.1–3.3，式 18、19、23、28。[作者全文](https://arxiv.org/html/2106.14878v2) | 不可伸长中线、截面随切向旋转，磁势密度为负的旋转磁化与规定场点积。均匀场中仅有磁力偶。 | 使用变截面 EI 和磁面积，加有限模块及自重。切向磁化用 A/m，向上 B 用 T，能量每参考长度为 −Mr·Am·B·sinθ。若给的是剩磁通密度，需核对材料定义与相对磁导率；本例直接指定 Mr，无换算输入。 |
| BoTorch 0.17.2，约束 BO 教程的 Model initialization、闭环和约束采集。[教程](https://botorch.org/docs/v0.17.2/tutorials/closed_loop_botorch_only) | 目标与未知约束使用各自的后验，只从真实可行历史更新 incumbent。 | 确定性单点，使用解析约束 EI，避免批量蒙特卡洛采集开销。没有调用教程的 BoTorch 实现。 |
| Gardner 等，ICML 2014，模型化目标和约束；scikit-learn GPR 参数与预测接口。[论文](https://proceedings.mlr.press/v32/gardner14.html) · [API](https://scikit-learn.org/stable/modules/generated/sklearn.gaussian_process.GaussianProcessRegressor.html) | EI 乘同时可行概率；高斯后验由库计算。 | 独立输出、共享固定 Matérn 核，在 256 个候选中选最大值。每步更新后验；不拟合长度尺度。复杂度主要来自随历史增长的核矩阵与候选预测；见实测成本图。 |
| COMSOL 6.1 随产品安装的本地 Windows 命令和 Beam 手册，以及随产品提供的 large_deformation_beam.mph 模型定义。[Windows 命令](https://doc.comsol.com/6.1/doc/com.comsol.help.comsol/comsol_ref_running.37.31.html) · [结构力学手册](https://doc.comsol.com/6.1/doc/com.comsol.help.sme/StructuralMechanicsModuleUsersGuide.pdf) | 使用 batch/compile，确认接口 ID、有限转角和沿参考长度的载荷。 | 本机版本 6.1.0.252。按分段物理截面独立合成 EA、EI 和线密度，测量建模、网格、求解、取数。计时含 Java 冷启动。 |
