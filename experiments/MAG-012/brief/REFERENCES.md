# 只读参考和迁移说明

先看文件目录中的 PACKAGE.txt 确定版本。所有版本任务一致。源文件只用于查阅和复制必要实现。不要将历史程序原地导入或在历史目录启动求解器。尤其不要照搬旧版发布脚本。

## 1　MAG-005 是主干

资料来自用户上传的原始复现包，原 ZIP 的 SHA-256 为 `ec11879a101a51b57db500ca151d2cfe8133d996bbef6124fba65fb4186af1ac`。旧清单所列 628 项在打包前均已核对。源码在 [refs/mag005/MAG-005](refs/mag005/MAG-005/README.md)，同级保留 MAG-004 的 R2099 预检依赖。

| 阅读路径 | 取用部分 | 需要替换的旧假设 |
|---|---|---|
| design.py | birth、field、level、decode | 去掉独立 Voronoi 充磁站点 U。zones 可改为实际连通芯与角度的列表。Q 中第 0 件是电池，第 1 件是 PCB。 |
| grid.py、plane.py | 厚度积分与二维筛选 | 固定 6/3.8 mm 宽、旧材料与载荷、固定场轴比、旧预热及 24 帧不能直接照搬。 |
| preflight.py、evolve.py、choose.py | 预检、成对试探、结构操作、分格和亲代 | 旧校准只来自一个种子。修改 U 时同步更新初形、变异、散列与夹角单位。检查母体和子代实体对应。 |
| solid.py、verify.py、guarded.py、audited.py | 旧三维验收与复查思路 | 旧三维主模型没有完整自接触，self_hits 为零不足以证明无自交。复核名单随新结果产生。 |
| run/proposals.csv、archive.json、formal、ancestry | 384 个提案、档案和亲代原始轨迹 | 41 个速度达标件来自 7 个独立起点，不能作为 41 次独立发现。 |
| run/reviewed.csv、grid_decode.csv、guard_checks.csv | 失效和离散差异 | E 十层低摩擦结果因自交作废，F 在两档细采样下未恢复材料预算。 |

旧脚本有导入即读写目录的逻辑，包括 evolve.py 导入时读 calibration.json、verify.py 读取 picks.json。重新组织路径，按新配置生成全新缓存。旧程序 005 以 mm、mg、秒计，011 为 mm、mg、毫秒。005 基函数旋角为弧度，器件与充磁角为度。时间、力、磁化、方向、温启动与帧采样全部核对。不要把 005 的 60 微秒阻尼时间当成 011 的动力黏度。

[旧 C 的形态和分段位移](refs/figures/MAG005_C_结构与分段位移.png) 展示真实旧结果。[单向近似](refs/figures/MAG005_C_单芯单向投影.png) 只做了几何与磁矩投影，没有重跑运动。旧 C 的祖先含四芯，终代右芯含多个方向。严禁将它作为 012 的合格起点、目标模板或已证实可制造的设计。

## 2　已有三维、伴随和后台实现

[固定提交](https://github.com/zheng1524/comsol/tree/51f87fc35cd618a84ed398754e2906643d7275f5/experiments/MAG-011) 的源码与方法快照在 refs/pinned/experiments/MAG-011。同步附 009 V2、010 的 METHOD.md。快照经 Git 文件对象校验，包含主要程序、数值配置和部分轻量记录。历史报告中的其他图片、运行目录与缓存不随快照分发，完整历史在原分支。

- common.py + config.json + correction.json 共同确定有效参数。mechanics.py 的旧 MU 是模块级常数，务必让两种地面真正到达编译内核与反传。
- mechanics.py、material.py、solid.py、adjoint.py、shape.py、measure.py 分别用于核对接触、材料、实体可行性、伴随、投影与测量。旧单舱逻辑须改成两套独立刚体力、力矩、惯量和黏结映射，避免重叠重复计量。
- account.py、trajectory.py、worker.py、publish.py 提供账本和恢复例子。不要沿用旧路径、固定编号、旧分支、Windows 进程锁或写死的三芯队列。适配当前操作系统。
- 011 旧结果中出现过短时通过、长时翻倒，以及小扰动梯度正确、完整步长仍失效。每一项实际收益都要用正算独立核实。

## 3　离线分析工具

用 Python 3.10+ 和 NumPy 在交接包根目录执行 `python tools/check_inputs.py`。脚本核对包内文件、旧 C 谱系 8 条二维轨迹、010 两组历史时序与简单解析信号。不会启动仿真和推送。

可将 tools/decompose.py 复制到 012。每个工况输入一份仅含完整计分窗的等时隔 CSV。必需列为 frame、x_cm_mm，可选同步列为 x_L_mm、x_R_mm、w_left。frame 从 0 连续编号，4 周期、每周期 40 个区间共 161 行，首尾均包括。若只保存质心，仍可获得分段表。弱承载份额留空。只有同步有效时才做波动分析。

示例命令为 `python tools/decompose.py scored.csv --n 40`。如有实测或重复试算确定的幅值噪声下限，加上 `--floor-L` 与 `--floor-w` 两个数值参数，单位分别为 mm 和份额。这两个量未提供时不输出相位结论。first_fraction 是相位平均基频所解释的全段去均值方差比例。还须人工核对跨周期及测点稳定性。脚本不处理多工况混排、时标对齐或求解器导数。

旧 C 的对账表在 checks/C_quarters.csv。005 旧 ancestry 轨迹已去掉预热，每周期 24 个区间，不能再次删掉 120 帧。旧 010 两站点波动分析和原始输入在 [refs/mag010_wave](refs/mag010_wave/README.md)。仅需复算旧 010 时，在可写临时目录运行 `python /path/to/MAG012/tools/replay_010.py`，依赖 NumPy、SciPy。它对历史文件做离线运算，不启动 COMSOL。原测点、节点号和左半区分界不可硬套到 012。
