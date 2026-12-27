# MAG-017A 复算与证据导航

[实验结论](REPORT.md) · [历史核查](study/HISTORY.md) · [输入映射](preserved/study/bindings.csv) · [候选与淘汰](study/decisions.csv) · [清理](CLEANUP.md)

## 版本与保全

构建于 [97ebd08](https://github.com/zheng1524/comsol/commit/97ebd08e7a7c98ead24f691b2c275689d0bbbca4)，首算前已提交[输入和判据](https://github.com/zheng1524/comsol/commit/b0384d4c9a3b106b2e7d143811740eb56d275029)。压缩包 MAG017A_V3.zip 的 SHA-256 为 `c1d06dc50c16d1811ef7f261956973ddf9b14000dd1d8f5c8d48c341d04eb59b`。原始 [运行说明](HANDOFF.md) 说明交接时状态。根目录的 nominations.csv 仍是空模板，实际提名位于 [study/nominations.csv](study/nominations.csv)。[SHA256.txt](SHA256.txt) 绑定原包文件，其中原 README.md 以 HANDOFF.md 保存。[计划](preserved/plan_all.csv)、[冻结规则](preserved/rules.json)、[版本与启动账本](preserved/study/charges.json) 和[全部保全哈希](preserved/manifest.sha256) 绑定本次试验。

可只复制 preserved 和 readback17.py 两项到独立目录。输入、重跑程序、工况、各件判定、复核记录和关键轨迹均在 preserved 下。精确复核使用本次 Python 3.13.12、NumPy 2.5.5、SciPy 1.18.1、Numba 0.68.1。绘图另需 Pillow、contourpy、imageio-ffmpeg 和中文字体。字体可用环境变量 MAG_FONT、MAG_FONT_BOLD 指定。按位签名受数值库及平台影响。先在 MAG-017A 目录运行下面第一条，单独复算时再用后两条。replay 写入独立的 preserved/local/replay-* 目录，保持原账本不变。复算会消耗新预算。本次交付只做证据回读，无额外试跑。

```powershell
python -B readback17.py
python -B preserved/run17.py replay B05_common
python -B preserved/run17.py replay N17004_common N17007_common
```

普通输入用 [plan_all.csv](plan_all.csv) 的 run_id。额外三次边缘复核用以下入口。仅在要复算相应诊断时运行。

```powershell
python -B preserved/tools/edge17.py 4 --replay
python -B preserved/tools/revisit17.py --replay
```

## 从原始文件检查

完整检出需有 MAG-015 和 MAG-016。以下静态步骤不推进时间。输入的文件名和数组字段由原包定义，额外 3 件沿用原角度。复查时将输出指向临时目录。

```powershell
New-Item -ItemType Directory -Force -Path local | Out-Null
python -B prepare17.py .. --out local/base.csv
python -B check17.py ../MAG-016 --in-dir design --out local/static.csv
python -B history17.py .. --nominees study/nominations.csv --out local/all.csv
```

原始 12 件和历史 5 件的 JSON 与 NPZ 原样保存在 preserved/inputs，同一构型的不同磁向共享几何。正式复算用 bind17.inputs 读取每行 pose 和 a。以正值网格的 X 均值排序，相同则依次用 Z 和芯号。共同磁向沿低、高 X 分别为 +44.197956° 和 −152.414991°。配对磁向来自对应 N 件。实际运动按实体芯号，全程参考磁向固定。整芯磁化 105 kA/m。bind17.build 直接用正算材料的两列磁载荷系数和两列单元分芯体积最小二乘反解角度，检查满秩、模长和残差。实际输入签名覆盖单元、材料、接触、质量、粘结、两刚件和静止初态。键另含版本、工况、计划及判据。

## 力学与量测

- 用固定版本 MAG-015 的三维 Q1 自研显式步进。改动为 material.py 加入逐件积分补偿、mechanics.py 每帧检查时限。硅胶与磁材用量取 10400 和 2800 mm³，分芯目标用各自硬几何实测值。外壳和刚件积分用标量偏移校准，双芯用两变量体积补偿。背景名义网格 32×6×8，每单元 6×8×6 个采样点。原几何和角度不改。旧自研的 1.00969 和本次 S00 的差异包含积分映射变化。
- 干 ABS，μ=0.52，T=120 ms，步长 0.024 ms。重力在 0–0.5T 线性加载，圆场 2–3T 平滑上升，峰值取 √562.5 mT。由静止解 40000 步，输出 321 帧。整机质心按所有软体节点质量、500 mg 电池和 802 mg PCB 同时计算。PCB 初始水平，侧倾用局部 Y 轴在 YZ 面的投影方向展开。俯仰或翻转很大时该角坐标可绕周，另检验 PCB 局部 Y 轴是否朝上。
- 末四周期有 160 个等间隔左端采样，位移含 8T 终点。合格要求四周期 ΔX 均正，后两周期均值较前两周期下降超过 25% 且绝对下降大于 0.08 mm 时拒绝。末两次连续下降，终值低于峰值 70% 且下降大于 0.08 mm 也拒绝。全程侧倾峰不超过 12°，相对 4T 横漂峰不超过 2 mm。
- 相邻两周期同向且各自 |ΔZ| 大于 0.35 mm、法向载荷加权的横向绝对滑移积分均大于 0.50 mm，记为持续侧滑。积分只计支撑高于 0.01 倍重的采样。平均支撑用全部计分步的法向冲量除以重力冲量，须在 0.8–1.2 内。另用竖向动量平衡复核。弱承载小于 0.1 倍重。相邻两个 3 ms 采样均不超过 10⁻⁸ 倍重或步级连续无支撑达 6 ms，判离地不合格。个别弱载点不能单独推断腾空。
- 所有活动单元在积分点检查 0.15 < J < 4。中断保留最后有效帧、最后帧的填充率与行列式、停步编号，不给 D。完整但不稳保留观测 D，排除出合格统计。接触力为近似正则模型，微量边缘积分可能延长非零弱支撑，不能等同于实物接触时长。自研的刚性嵌件采用有限刚度粘结，见结果的 max_bond_mm。未作实物、接触模型收敛或正式 COMSOL 认证。
- 重读 preserved/study/tracks 中的 nm×10⁻⁶ mm 位移和 x0，能恢复三维节点。cm、R、load、slip、cop、low 保持双精度。stats 第六列为分帧法向冲量除全质量。partial 只有截止前的轨迹，其 load 表示前一段平均支撑。回放用三维等值截线、Q1 插值和刚件自身旋转平移。投影重叠不代表碰撞。固定视窗外显示质心坐标，中断后留空。MP4 每 6 ms 取帧，15 帧每秒，4T 处位移计数重新起算。GIF 仅含 4T–8T。
- 仅重画图表时，可在另一个完整副本运行 `python -B views17.py shortlist N_common B_common N_paired B_paired history edge` 和 `python -B motion17.py`。archive17.py 恢复历史表，audit17.py 复查试验与导出周期和相位，choose17.py 汇总候选。完整性和回放检查用 `python -B verify17.py`。运行批次的顺序为 front、rest、edge17.py 4、resume17.py、revisit17.py。已结账的批次请使用 replay 入口。

下一阶段以本轮入选角度为初值，每芯允许独立、连续、整块均匀的参考磁向，角度需明确进入导数链。形状与两个角共享推进目标，刚件位姿及分芯体积按各自初形固定。仅在确认起点后启用。
