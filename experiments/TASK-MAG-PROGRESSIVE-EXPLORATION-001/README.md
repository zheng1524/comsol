# 固定磁材与被动负载的渐进参数优化

实验在固定磁材总量、两个完整模块合质心和驱动磁场的条件下，比较提前优化粗分布再开放局部厚度、以及直接开放全部厚度参数两条路线。所有策略共用同一平面大转角梁模型。材料与安装参数为探索假设。[完整报告](REPORT.md) · [模型假设](docs/model.md) · [调研依据](docs/research.md)

## 已发布的数据

- [主对照](results/main) 使用 4 种策略，每种策略 200 次评价、5 个种子。[汇总表](results/main/summary.csv)记录各次运行的终值、首次达标次数、求解和优化耗时。
- [预试跑](results/pilot)、[60 次评价的小预算对照](results/small)和[收紧下垂上限的对照](results/tight)各自保留清单和逐次 JSONL。四批共 5,520 行，每行对应一次设计评价。
- [图表](figures)、[基础校核](results/quick.json)、[细网格复核](results/main/top10_refined.csv)和[断点重放](results/replay.json)可与优化结果对读。
- [COMSOL 模型源码与复现说明](comsol/README.md)包含 3 个设计共 15 个端高的核验，以及原生 Beam 收敛边界。

## Python 复现

从本实验目录执行。归档环境为 64 位 Python 3.13.12，依赖版本见 [requirements.txt](requirements.txt)。以下为 PowerShell 命令。

```powershell
python -m venv .venv
& .\.venv\Scripts\python.exe -m pip install -r requirements.txt
& .\.venv\Scripts\python.exe checks\quick.py
& .\.venv\Scripts\python.exe src\compare.py --plan configs\main.json --out rerun\main
& .\.venv\Scripts\python.exe checks\resume.py
& .\.venv\Scripts\python.exe src\analyze.py
```

compare.py 向指定目录逐次记录并支持用同一命令续跑。替换 --plan 可复现其他预算。analyze.py 默认读取归档的 results/small、results/main 和 results/tight 并重绘图表。quick.py、analyze.py 和 resume.py 会刷新对应的派生文件。运行耗时取决于机器。
