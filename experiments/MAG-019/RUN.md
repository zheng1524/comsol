# MAG-019　计算定义、验证与恢复

## 环境及证据

本目录相对依赖同一 Git 树中的 MAG-014、017A、017B、017D、017E 与 018。原生瞬态求解只用 COMSOL 6.1。Python 负责几何、原生 Java 输入、调度、审计、差分和出图。没有用自研动力学模型补轨迹。验证环境为 Windows、PowerShell 7、Python 3.13.12、NumPy 2.5.5、SciPy 1.18.1、Numba 0.68.1、Matplotlib 3.11.2、psutil 6.1.1，中文字体微软雅黑或 Noto Sans CJK SC。

- [engine19.py](engine19.py) 读取 MAG-017A 封存隐式场，验证哈希、磁芯体积和可制造性。B05/B03 用原 MAG-017B 的平整安装区域。不能套用 019 系列窗口，否则 B05 会少 72 mm³ 水凝胶。每个初形独立冻结网格占据集合，H 原形的材料表哈希必须和 MAG-017E 同初形记录一致。[质量与映射](results/map_checks.json)
- [原生装配](../MAG-018/mesh18.py)、[执行](../MAG-018/native18.py)、[审计](../MAG-018/observe18.py) 沿用上轮实现。所有求解、缓存与输出分目录。核查执行返回、内部时间步、网格、材料表、输入磁向、每毫秒节点与质心、刚件拟合、雅可比、地面、重力平衡和翻覆。输出间隔 1 ms，不等于内部永远固定步长。细分步另有核对记录。
- 运行摘要在 [STATUS.md](STATUS.md)。结果目录内 plans 是重建输入，native 是完整配置与哈希，metrics 是审计和物理标志，traces 是 1 ms 原坐标记录，probe 是核对后的 PCB 中心、单位法线及来源哈希，choices 是各阶段锁定决策。只有 metrics 存在且 solved 为真才算有完整轨迹。输入存在不能当作完成。
- 原生日志和全节点位移保留在本地。仅用 Git 已收录的结果即可复算图、质心步态和虚拟读数。原始 018 的三份 PCB 几何记录从原生文件提取并校验质心、旋转和哈希后归档。两轮出现同名 HA、HB 时按各自 probe 目录区分，旧回放用 results/probe/MAG018，新增终点用 results/probe。

## 模型和运行顺序

地面 Z=0，X 前、Y 左、Z 上，世界向量为 (X旧, −Z旧, Y旧)。输入字典 rig.z 表示旧横向，本批为零。球心为 (x, 0, −h) mm，h 是距地面深度，不是距质心或体表的距离。固定直径 50 mm 球磁体、Br 1.22 T、两芯磁化强度 105 kA/m、磁向 +44.198° 和 −152.415°，只有 M 系列变磁向。P 启动先预加载两个周期，随后磁矩按 +Z → +X → −Z → −X 循环。比较起转以后的运动。

| 阶段 | 计算与选择 | 上限 |
|---|---|---:|
| P01–P08 | B05 和 B03 同场成对比较。球心 X 为 50 mm，深度依次 68、76、60 mm，120 ms。各组选出已有最好深度，第二步 X 大于 0.35 mm 时改 150 ms，否则改 X=22 mm。无可评分项时用 80 mm 深度、X=50、150 ms 试探。 | 8 L2 |
| W0、W1 | 优先每初形一个候选，增加到四周期，用后两周期重排。 | 2 L4 |
| H0 | 固定共同起点，原网格检查六周期。物理告警独立记录，保留探索机会。若无合格父体，端点仅作诊断。 | 1 H6 |
| G0p 至 G3m | 四阶 Hadamard 行分别乘 ±0.36 作联合形态差分。 | 8 L4 |
| TF、TA、TB、TS | 仅前进、修正前进、修正左移、兼顾稳定覆盖。完全相同的提案只算一次。 | ≤4 L4 |
| Mpair、Mdiff | 原形的另一对历史磁向，或两芯分别 +15°、−15°。两项为探索对照。 | 2 L4 |
| HA、HB | 目标各选一个原网格六周期复核。直接提案距本分支最佳得分不超过 0.03 时优先，其他情况标记替补。 | ≤2 H6 |

L 使用 16 × 6 × 5 网格，每例 4 核，最多同时两例。H 使用 32 × 6 × 8 网格，每例 8 核串行。数字 2、4、6 指驱动周期，不含预加载。最多 27 个原生工况。首对实测约 15 分钟，旧 H6 在 180 ms 周期约 68–77 分钟。按四周期耗时增加、三个原网格复核及磁源自适应，连续运行的初估约 8–11 小时。睡眠、收敛和后台负载会改变进度。

## 如何选择和优化

[分析程序](motion19.py) 用逐毫秒地面路程 S 和带符号的目标净位移算方向利用率。每圈的质心去趋势摆幅取扣除端点连线后的峰峰值。机体轴按相邻时刻展开偏航的中点投影。全程、后段、逐圈分开，L2 后段仅指第二圈。接触峰值以自重为单位，flight_ms 为最长连续法向支撑小于 1e−8 倍自重的读出长度。motion 中的 thin 是低于 0.05 倍自重的样本数，两者不能混用。原始物理审计中的姿态峰值含预加载，运动分窗数值只含该窗。

[调度与求解](pilot19.py) 的初形分数为后段每圈前进的 45%、后段最差步的 30% 和全程每圈前进的 25% 之和。逐项取世界和机体系较小的前进值。航向、侧倾、冲击超过 10°、8°、7 倍自重才进入扣分，合计至多 0.25。前进利用率低于 0.25 额外至多扣 0.12。数值和几何无效不可选，只有冲击、倾斜、近零支撑、俯仰动态标志可保留作探索。近零支撑在本先导独立验收，并未对它构造可微损失。

[四个形态模式](shape19.py) 分别为前后接触面重分配、两芯相对高度、对角接触变化和两芯共同侧移。修正背部体积并分别保持两芯体积，保护 PCB 安装面。每个探针在两张网格上预检遗漏体积与边界。16 个几何试件的三表面合成 RMS 为 54.1–57.0 μm，局部峰值 244–293 μm。[预检](results/geometry_preflight.json) 合成 RMS 为三张表面各自双向法向位移 RMS 的平方均值开根号，非体积权重。

用相对同一 W 的增量作最小二乘，在完整成对正负数据下等价于中心差分。响应含后段的机体前、左及世界 X、Y，整段的偏航变化、最大航向、侧倾、冲击，后段前进利用率和全程覆盖/圈、可读窗口比例。按 0.7 机体、0.3 世界组合目标梯度。A、B 交换主轴和被抑制轴。S 增加归一化覆盖与稳定时间梯度。用 SLSQP 在单位球内修正，要求主方向投影约 0.6 以上，按实测几何再缩放。此约束是对一阶方向的保护，不保证实际步长。几何上限为三面 RMS 85 μm、局部峰值 520 μm。若无可辨梯度，回退到预设方向作探查。若约束求解失败，保留主方向。重复、替补和证据不足均须披露。当前只有单轮，不能据此证明收敛或得到最佳信赖域。

[巡检几何定义与确认标准](IROS.md) 使用运动窗口内的 PCB 中心、法线与参考平面交点。首对的等长目标带复核见 [coverage19.py](coverage19.py)。主报告无光学模型，不估计电子噪声、曝光、遮挡或真实识别率。

## 重放、运行与断点

在本目录使用 PowerShell。从保存的 CSV 与元数据复算时无需 COMSOL。下方命令使用项目已配置的解释器，其他计算机可将 $py 改为上述依赖环境下的 Python。使用当前工作区绝对路径只为展示本机恢复方法。

```powershell
$py = 'D:/workplace/crawl002-env/Scripts/python.exe'
$env:PYTHONDONTWRITEBYTECODE = '1'
$env:PYTHONIOENCODING = 'utf-8'
$env:NUMBA_NUM_THREADS = '3'
$env:MPLCONFIGDIR = Join-Path (Get-Location) 'local/mpl'
& $py -B validate19.py
& $py -B evidence19.py
& $py -B coverage19.py
& $py -B report19.py progress
& $py -B robust19.py
& $py -B compare19.py
```

复算会在本目录重写图表和摘要。report19.py 调用 [diagnostics19.py](diagnostics19.py) 计算取样间隔和探头角度的敏感性。固定倾角下射线方向为 PCB 法线乘角度余弦加机体纵轴乘角度正弦。机体纵轴由每毫秒的俯仰和偏航重建，验证它与 PCB 法线正交，并核对零倾角结果。理想竖直对照不改变中心轨迹。各设置都从相同初始水平原点统计。

新求解需要有效的 COMSOL 6.1 许可、原生编译器和批处理。COMSOL_ROOT 默认为 D:/comsol/COMSOL61/Multiphysics。MAG019_CACHE 默认为本机 LOCALAPPDATA/MAG019-comsol/pilot1，换机或独立复现应另设空目录。保留结果重建报告时无需该缓存。历史结果和先导的新增输出不混写。

```powershell
Get-Content -LiteralPath local/state.json
Get-Content -LiteralPath local/pilot.out -Tail 6
Get-Content -LiteralPath local/pilot.err -Tail 6
Get-Content -LiteralPath local/publication.log -Tail 6 -ErrorAction SilentlyContinue
```

只有确认控制进程已退出或重启后才执行下列续跑。当前批次运行中无需额外开进程。初次部署或缓存缺失时执行 static 重建冻结网格，保留已有几何预检。若从最初的空结果目录重新开始，先运行 shape19.py 和 evidence19.py，并保留历史 probe/MAG018 的六个归档文件与原仓库数据。

```powershell
& $py -B validate19.py static
if ($LASTEXITCODE -ne 0) { throw 'static verification failed' }
Start-Process -FilePath $py -ArgumentList '-B -u pilot19.py' -WindowStyle Hidden -WorkingDirectory (Get-Location).Path -RedirectStandardOutput 'local/resume.out' -RedirectStandardError 'local/resume.err' -PassThru
```

控制器独占本目录的文件锁，按 plans 与 choices 复用已完成案例，拒绝覆盖不同输入。用 PID 与进程出生时间核对存活求解器。已写入完整结束标志的原生日志可以重新审计。突然断电时只保证恢复到已完成案例，不能从任意非线性步恢复。若 reserved.json 存在、进程死亡且无完成标志，应保存中断目录和日志并单独登记重试，不要将中断标记直接视为成功。

每个阶段运行 [report19.py](report19.py) 和 [publish19.ps1](publish19.ps1)，仅提交当前实验结果目录、图和状态，普通推送到 experiment/mag-019-payload 并核对远端 SHA。发布失败不会丢弃计算结果。检查 local/publication.log 中的 Verified 行和当前 Git 分支。若只有交付待重试，在确认没有无关暂存内容后执行下列命令。

```powershell
& ./publish19.ps1 -Stage progress
```
