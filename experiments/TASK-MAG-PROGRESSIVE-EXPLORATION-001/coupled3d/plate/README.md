# COMSOL 三维磁场–结构耦合与候选评价

在 COMSOL 6.1 中完成了四个板厚候选的独立三维求解，包括一次由前三次实测结果生成候选、再交回 COMSOL 评价的完整循环。初始间隙均为 5 mm，单候选从编译到保存解耗时 113–144 秒。

| 板厚 (mm) | 用途 | 最大上抬 (mm) | 板内平均磁通密度 (T) | 峰值应力 (MPa) | 整板磁力 (N) |
|---:|---|---:|---:|---:|---:|
| 1.00 | 基线 | 1.253 | 1.359 | 117.49 | 87.66 |
| 0.85 | 初选 | 1.364 | 1.426 | 121.27 | 78.14 |
| 1.15 | 初选 | 1.137 | 1.290 | 112.11 | 95.76 |
| 0.75 | 反馈生成后实算 | 1.433 | 1.474 | 122.98 | 71.16 |

较厚的板承受更大磁力，较薄的板有更大位移。三个初选的位移都低于示范目标 1.566 mm。评价器沿减薄方向再试 0.10 mm，把最接近目标的误差由 12.88% 降到 8.50%。这个目标仅用于检验反馈流程。

**耦合检查。** 在相同基线几何上关闭磁力耦合，位移、应力和结构支反力均降为零，磁场积分所得吸力从 87.66 N 变为 74.33 N。耦合后铁板靠近磁体，磁场和结构响应均随之改变。四个候选中，两个物理接口独立给出的磁力与反向支反力相差 0.021%–0.095%。

**网格检查。** 基线网格从 59,576 加密至 77,883 自由度后，位移由 1.25288 变为 1.25161 mm（−0.102%），磁力由 87.660 变为 87.452 N（−0.237%），峰值应力由 117.49 变为 118.89 MPa（+1.19%）。这次加密给出了局部敏感性；严格收敛阶、材料误差和实物精度仍待验证。

**场分布与保存检查。** 重复基线求解得到相同的五项物理输出。下图按未变形坐标绘制铁板朝向磁体的一面，长度方向从中面对称线延伸到夹持端。使用 1,384 个铁板侧采样点，过滤了同一平面上位移和应力均无定义的 4,503 条空气侧记录。通过原生 COMSOL 批处理重新打开带有三维结果图组的 MPH，另存后其中 13 个二进制解数据块逐一通过 SHA-256 校验。[表面场值](results/surface.csv) · [重新打开校验记录](results/reopen.json)

![四分之一铁板上表面的竖向位移和磁通密度幅值](results/fields.png)

## 模型

本实验使用 COMSOL 6.1 应用库中的 *Deformation of an Iron Plate by Magnetic Force*。全板参考长 200 mm、宽 60 mm。求解域为四分之一三维实体，包括铁板、马蹄形永磁体及周围空气。磁场用无电流磁标势描述，软铁采用非线性 B–H 关系。磁力通过 Magnetic Forces 耦合至 Solid Mechanics，空气域用移动网格随铁板变形，稳态分离求解器迭代更新磁标势、结构位移、空间网格位移。模型保留几何非线性和官方的两组对称切面边界条件。[COMSOL 6.1 算例说明](https://doc.comsol.com/6.1/doc/com.comsol.help.models.acdc.plate_deflected_by_magnet/models.acdc.plate_deflected_by_magnet.pdf)

## 候选及输出

每次在独立进程从应用库加载副本，关闭模板的间隙参数扫描，清除当前解，设置初始间隙和板厚，重建几何、网格并求解。所有数值从本次 sol1 创建的数据集读取。模型保存成功且七项输出均为有限值后才记录 solved。每个候选独立保存输入源码、退出码、编译与求解日志、计时、数值和已求解的 MPH。

- 初选固定间隙 5 mm，比较 0.85、1.00、1.15 mm 三个板厚。以最大向上位移、板内平均磁通密度、峰值 von Mises 应力、整板磁力和支反力描述响应。力按对称性乘四，位移、应力和平均磁通密度直接取自求解域。磁力由磁场接口的后处理积分给出，支反力来自结构接口。
- 独立诊断在基线几何关闭 Magnetic Forces，保留永磁体和磁场方程。对照磁力、磁通密度与位移的变化可观察结构变形对磁场解的影响。
- 单次网格敏感性诊断保持基线几何，将应用库参数 ap 从 0 提至 0.25，令两类网格尺寸上限分别从 5、20 mm 缩至 4.35、17.5 mm。选择中间档是为控制本机内存开销；两套网格仅给出一次加密的变化量。
- 候选反馈示例以基线最大位移的 1.25 倍为指定响应。先用三个实际结果检查目标是否被夹住；若有区间，就线性插值生成新板厚。若目标在样本范围外，按最近两点斜率朝目标试探一次，步长上限 0.10 mm、板厚范围 0.70–1.30 mm。新候选仍需调用 COMSOL 独立求解。结果仅用于实测这个评价流程。

## 在 Windows 复现

需要 COMSOL 6.1、相应接口和本地应用库，以及 Python 3。后处理绘图使用 NumPy 和 Matplotlib。先将环境变量 COMSOL_ROOT 指向本机含 bin/win64 的 Multiphysics 目录，从本实验目录运行。每次复现使用新的输出目录，防止覆盖既有记录。

```powershell
$run = 'runs/reproduction'
python run.py --root $env:COMSOL_ROOT --out $run --cases baseline thin thick uncoupled
python propose.py $run "$run/feedback.json"
python run.py --root $env:COMSOL_ROOT --out $run --designs "$run/feedback.json"
python run.py --root $env:COMSOL_ROOT --out $run --cases fine view_baseline
python summarize.py $run "$run/tables"
python sample.py "$run/view_baseline" "$run/tables/surface.csv"
python plot_surface.py "$run/tables/surface.csv" "$run/tables/fields.png"
python reopen.py --root $env:COMSOL_ROOT "$run/view_baseline/solved_Coupled.mph" "$run/reopened"
```

评价自定义候选时，将下例保存为 UTF-8 JSON，然后通过 run.py 的 --designs 参数传入。id 在同一次实验中唯一。

```json
[{"id":"plate_095","gap_mm":5,"plate_mm":0.95}]
```

应用库原模型从用户自己的 COMSOL 安装加载。此目录提供驱动代码和数值结果。该板的磁吸引机制、尺寸和支承与固定磁材软梁不同，上一轮的八区厚度向量和模块布局需要单独的三维几何映射。

首次尝试在新的 Java 批处理进程里读取本地 MPH 时，COMSOL 的文件访问设置阻止了读取。最终复现命令在求解进程内提取场值，再用原生批处理的 `-inputfile` 和 `-norun` 重新打开保存的 MPH。原有 COMSOL 安全设置得以保留。

## 如何读结果

[候选汇总](results/candidates.csv)按提交的案例分别给出模型维度、自由度数、分离迭代轮数及完整冷启动耗时。full_magnetic_Fz_N 为整板向上磁力，full_support_minus_Rz_N 为取相反符号后的整板支反力。对于启用耦合的静力解，force_difference_pct 以磁力幅值为分母计算两种取力方式的相对差。关闭耦合时，磁场仍可独立积分出吸力，支座只承受实际传至结构的载荷。gap_minus_max_w_mm 是初始间隙减全板最大上抬量，提供保守的竖向间隙估计。

[逐次记录](results/records.json)保存每个案例的源应用模型和包装模板哈希、加载及网格阶段时间、研究求解时间和输出单位。运行采用单进程、单求解线程。各记录的 models 字段是各自运行目录下的本地文件名；COMSOL 原始求解日志与 MPH 保存在运行目录中。
