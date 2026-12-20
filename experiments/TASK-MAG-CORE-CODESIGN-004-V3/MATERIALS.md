# 材料与假设登记

本轮数值来自用户的 MAG-004 V3 预注册表。资料只用于确认量级，整批不据观察到的步长调整材料或外场。

|相|密度 kg/m³|E kPa|ν|黏度 Pa·s|来源|
|---|---:|---:|---:|---:|---|
|Ecoflex 00-30|1070|42.7|0.49|0.8|[厂商比重](https://www.smooth-on.com/products/ecoflex-00-30/)和 [Da Veiga 等表 II](https://eprints.whiterose.ac.uk/id/eprint/176469/1/RoboSoft_2021_Final_Tomas.pdf#page=4)|
|Ecoflex 00-30 + NdFeB|2500|163|0.49|0.8|[Wu 等，材料与方法](https://pmc.ncbi.nlm.nih.gov/articles/PMC9140972/)|
|电池等效体|2350|12000|0.30|0|占位模型|
|PCB 等效体|1800|12000|0.30|0|占位模型|

任务所引原稿 *An Evolutionary Design Framework for Hydrogel Robots with Embedded Magnetic Skeletons* IV-B 的配方按 A+B 总质量与约 5 µm 粉体质量 1∶2 理解，粉体约占质量 66.7%。本地未确认原稿独立副本。无 PVA、冻融或 Dragon Skin 参数。Wu 的同配比薄片模量 163±5 kPa、磁化强度 61.9 kA/m 用作先验。制样充磁场 1.8 T 与驱动场分开。纯胶 42.7 kPa 是至 100% 应变的拟合值，不能唯一确定大变形本构。

检查了现有仓库、相关工作区和下载目录的资料名。旧 MAG-003 的实测记录只有表头，旧 MAG-005 的 calibration.json 是仿真记录。未发现能确认属于本批的试件或驱动场图。没有可报告的本机材料测量或可比偏差。泊松比、黏性、摩擦、模块刚度和尺寸均为假设。真实磁粉牌号、固化、退磁、收缩、黏结、磁向均匀性、角度定位、封装和引线均待验证。

采用 [COMSOL 6.1 结构力学手册混合形式](https://doc.comsol.com/6.1/doc/com.comsol.help.sme/StructuralMechanicsModuleUsersGuide.pdf#page=438) 的低一阶辅助场原则，以 [Zhao 等的硬磁连续体模型](https://doi.org/10.1016/j.jmps.2018.10.008) 为磁功依据。每芯只有一个装配参考方向。外场为规定的理想均匀椭圆旋转场，忽略自场、磁芯相互作用和场梯度，尤其限制多芯比较。正则干摩擦仅近似湿滑表面，未建模液膜、面外失稳、层间滑移、翻滚接触或自接触力。
