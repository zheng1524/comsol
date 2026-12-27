# MAG-017A V3　运行说明

先读 TASK_MAG_017A_V3.md。V3 沿用 V2 的 12 件新构型、两件历史原版、图和 26 个基础输入，新增历史提名入口、筛后清理和正式更新的磁向规则。附图文件名中的 V2 标注几何版本。当前尚未执行动力学或清理。

## 接入

使用仓库 [zheng1524/comsol 的 97ebd08](https://github.com/zheng1524/comsol/tree/97ebd08e7a7c98ead24f691b2c275689d0bbbca4/experiments)。解压后工作目录为本包根目录。将下面的 /path/to/comsol/experiments 换成本机路径。Python 3.12、NumPy、SciPy、Numba，绘图另用 Matplotlib 和中文字体。

```bash
python prepare17.py /path/to/comsol/experiments
python check17.py /path/to/comsol/experiments/MAG-016 --in-dir design --out new_check.csv
```

第一条复核 14 件基础输入并输出 plan_checked.csv。第二条只检查 12 件新构型几何与静态材料映射。S00 与 R2_corrected 从 MAG-015/study/design 读取。初始核验值在 static12.csv 和 historic.csv 中。

## 自主提名并合并名单

先查看 MAG-015/study/outcomes.csv、screening.csv 和 MAG-016/study/motion.csv，再查其他满足物理与装配假设的记录。不要只看各轮最终接受的方案。对早期探索，不要把旧底窗、材质、刚件或驱动条件不同的构型直接混入。允许不同求解器的历史结果作为提名线索，注明原指标来源。

在 nominations.csv 每行填一件新增候选。source_json 为相对 experiments 的设计 JSON 路径，同目录须有同名 NPZ。family 写实际祖先或家族，evidence 写原始成绩表位置、案例、求解设置与关键数值，reason 写选择理由。不要重填 S00 或 R2_corrected。空表表示尚未提名，实际执行请先搜索。

```bash
python history17.py /path/to/comsol/experiments --nominees nominations.csv --out plan_all.csv
```

程序为基础表追加最多四件，校验字段、形状、哈希、配置、静态几何、分芯体积及完全重复项。同源近邻、完整轨迹、材料与工况证据需要结合日志判断。若历史记录格式不同，允许先做无损格式转换并留存原始引用和验证数据，不能通过修改物理假设来凑名额。合并表不决定调度顺序。先跑原历史及新增历史和共同磁向，随后完整配对补第二套。26 + 4 次时留下 2 次复核余量。

```python
from pathlib import Path
from history17 import read_csv, load_case
root = Path('/path/to/comsol/experiments')
for row in read_csv('plan_all.csv'):
    pose, a = load_case(root, row)
    print(row['run_id'], pose['angles'], row['input_id'])
```

本轮必须使用对应行的 pose 和 a，缓存键另加物理工况及版本。复用 MAG-015/screen.py 自研正算时去掉旧名单、旧预算、固定输出路径，补承载检查。所有候选都从静止复测，输出失败明细。选完后按任务书先保全再清理。清理后从独立保全目录重新读取拟继续使用的输入，核对哈希与实际角度。若无可安全释放项，报告检查范围和 0 字节。

## 配对与公平性

- N17001、02、04、05、07、09 是上一版六件探索型，按顺序与 B01–B06 组成六对。每对共同测试 S00 磁向和该 N 件原来的磁向。按两芯正值网格点平均 X 从小到大传递角度，实际求解传入值仍按磁芯编号。这个约定让两件接收相同的前后角度配置。在横向并排布局中没有唯一的对应方式，需保存分配顺序。配对按预设编号，未做形态匹配。
- common 是共同磁向，paired 为各对共用的另一套磁向。native 列指是否等于该构型自己的原始设置。比较两组用 common，辅以 paired 的配对差。允许每件各取较优合格磁向衡量工程成绩。两套磁向不能当作两个独立样本。
- S00 和 R2_corrected 在本次初筛沿用原磁向，均属于 3163_019。历史广义 α 结果在 [MAG-015 数据表](https://github.com/zheng1524/comsol/blob/97ebd08e7a7c98ead24f691b2c275689d0bbbca4/experiments/MAG-015/study/outcomes.csv)。S00、R1_free、R2_corrected 依次为 1.42955、1.50482、1.53281 mm/周期。同家族的中间构型也可提名。历史成绩只用于提名，所有历史版本按同样标准竞争。

## 几何与证据

design 中的 12 件，每件有一组 JSON 和 NPZ。数组 a 的形状为 (3,205,41,53)，依次是外包络、磁芯 1、磁芯 2，正值在内部，原点为 (−1,−1,−13) mm，间距 0.5 mm。Q 依次给出电池和 PCB 中心，tilt_deg 为电池 X、Z 旋转向量分量。充磁角以 X–Y 面内 +X 向 +Y 为正。PCB 水平底置，连续覆胶 1.5 mm。每件净硅胶 10,400 mm³，双芯共 2,800 mm³，总质量约 17.683 g。

N 组沿用上一版，允许侧向偏移，生成器为 seeds17.py。B 组选用六种预先指定的保守布局。双芯为圆角块，身体较薄，刚件居中，外壳及双芯初始时沿 Z 对称。稳妥型的高度、布局、对称性等同时改变，这一轮不能把性能差异归因于单独一项。B 组的圆角和对称是初始先验，正式更新时不要求保留这类形状。静态间距按网格采样，脱模与引线可达检查仍需实物验证。B04 的电池在 PCB 上方，需特别关注层间装配余量。

```bash
python steady17.py /path/to/comsol/experiments/MAG-016 --out steady_replay
python seeds17.py /path/to/comsol/experiments/MAG-016 --start 17001 --count 10 --out exploration_replay
```

两张 PNG 是侧视和俯视正投影，三维 HTML 可离线旋转和隐藏部件，采用简化网格。展示的是各自原始磁向，具体试验按 plan.csv。comparison.py 重画对照图时需将两件历史文件置于解压目录下的 history 子目录。

## 下一阶段的两芯磁向

仅在用户确认后的正式迭代中启用。沿用当前 X–Y 参考平面。设计变量为外包络场、两张磁芯场和两个独立周期角 θ₁、θ₂。Mᵢ = M₀ (cos θᵢ, sin θᵢ, 0)，参考磁化强度固定。角度按整芯共享，跨 ±180° 取最短角差。内部求导用弧度，记录用度。磁芯编号随实体保留，迭代中不要按 X 顺序重新交换角度。配对规则只用于初筛。

在 COMSOL 的磁载荷表达式中显式接入两个可求导的角度控制。MAG-016 的 9 列材料和接触控制并不自动提供这两项角梯度。可优先复用 4T、8T 伴随求导并相减除以 4。若求解器只读了外部预制的磁化常量表，应先核对角度确实进入导数链。通过一次固定几何的角度方向检查，再解释角度贡献。几何与角度的单位不同，分别定步幅，允许某项更新量自然为零。选一个关键步，用同一亲本比较只改形、只改角、联合改动，或在预算不足时明确哪些仅为一阶预测。实际增益不能直接相加。

## 下一阶段的解释边界

同预算下以两组各自截至当时的最佳合格 D 计算差距 G = D_B − D_N。若 N 初始落后，G 减小才说明缩小差距。若 N 从一开始领先，报告领先是否维持。两者都合格时才谈速度差，风险改善与绝对成绩分别报告。未合格者记录失败，避免用零速度掩盖。几何同化另看材料分布和外形变化。只有几个案例时结论限于这些案例。

MAG-016/mapping.py 第 57 行和 pullback.py 第 5、9 行原本绑定 S00。check17.py 只在临时副本中处理静态映射，尚未改动正式求解程序。正式更新时须按各起点冻结分芯体积，同一步使用同一背景网格，按当前亲本读取几何与体积补偿。去掉 MAG-016 为排除旧试探模板所加的正交约束。
