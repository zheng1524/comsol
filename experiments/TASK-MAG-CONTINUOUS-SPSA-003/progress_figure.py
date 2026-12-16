"""Plot only completed pairs in a pilot.py snapshot. No scores are imputed."""
import argparse
import json
from pathlib import Path

import numpy as np
from matplotlib.colors import LinearSegmentedColormap, Normalize
from matplotlib.patches import Rectangle
from matplotlib.ticker import NullLocator

from figures import plt, _panel, _label, _rule, INK, MUTED, RULE, MAG, ACCENT

METHODS = {
    'A': '自适应升阶 · 多工况', 'F': '固定升阶 · 多工况',
    'D': '直接九维 · 多工况', 'N': '自适应升阶 · 名义工况',
    'C': '固定六维 · 多工况',
}
NAMES = ['磁层 m1', '身体 h1', '充磁 t0', '充磁 t1', '电池 b',
         'PCB p', '磁层 m2', '身体 h2', '充磁 t2']
SCALE = LinearSegmentedColormap.from_list('signed', ['#ab4024', '#fffdf8', MAG])
GRAY, ORANGE = '#e1e8eb', '#a56410'


def read_snapshot(root):
    history = json.loads((root/'history.json').read_text(encoding='utf8'))
    threshold = float(json.loads((root/'lock.json').read_text(encoding='utf8'))['rules']['threshold'])
    if not history or not np.isfinite(threshold) or threshold <= 0:
        raise ValueError('Missing groups or invalid resolution threshold')
    groups, seeds, all_gaps, z_abs = {}, set(), [], []
    for method, state in history.items():
        rows = state['updates']
        first = rows[0] if rows else state['next']
        seeds.add(first['seed'])
        z = [first['z']]
        opened = [set(first['opened'])]
        gaps = []
        for t, r in enumerate(rows, 1):
            if (r['method'] != method or r['t'] != t or r['seed'] != first['seed'] or
                    r['threshold'] != threshold or r['z'] != z[-1]):
                raise ValueError(f'Inconsistent {method} history at iteration {t}')
            z.append(r['after'])
            opened.append(set(r['opened']) | set(r['released']))
            a, b = r['q_plus'], r['q_minus']
            if a is None or b is None:
                if r['reason'] not in ('geometry_rejected', 'invalid_pair'):
                    raise ValueError('Unmarked missing pair')
                gaps.append(None)
            else:
                if not np.isfinite(a-b) or (abs(a-b) <= threshold) != r['weak']:
                    raise ValueError('Score difference inconsistent with lock')
                gaps.append(a-b)
                all_gaps.append(abs(a-b))
        arr = np.asarray(z, float)
        if (arr.shape != (len(rows)+1, 9) or not np.isfinite(arr).all()
                or state['center'] != z[-1] or np.max(abs(arr)) > 1):
            raise ValueError(f'Invalid center for {method}')
        z_abs.append(float(np.max(abs(arr))))
        groups[method] = rows, arr, opened, gaps
    if len(seeds) != 1:
        raise ValueError('Unpaired training seeds')
    # The frozen schedule uses 12 rounds. Do not fill unfinished rounds with zeros.
    n = max(12, max(len(r) for r, *_ in groups.values()))
    return groups, n, seeds.pop(), threshold, max(.1, np.ceil(10*max(z_abs))/10), max(all_gaps, default=0.)


def center_panel(ax, rows, z, opened, n, norm):
    cols = np.arange(n+1)
    ax.set(xlim=(-.5, n+.5), ylim=(8.5, -.5), xticks=cols,
           yticks=range(9), yticklabels=NAMES, facecolor='#f6f8f9')
    for t, coords in enumerate(z):
        for j, x in enumerate(coords):
            if j not in opened[t]:
                if x != 0:
                    raise ValueError('Closed coefficient changed')
                fill, text, color = GRAY, '–', '#7b939e'
            else:
                fill = SCALE(norm(x))
                text = '0' if x == 0 else f'{x:.2f}'.replace('-0.00', '0.00')
                color = 'white' if abs(x) >= .65*norm.vmax else INK
            ax.add_patch(Rectangle((t-.5, j-.5), 1, 1, facecolor=fill, edgecolor='white', lw=.6))
            ax.text(t, j, text, color=color, fontsize=7.3, ha='center', va='center')
        if t:
            for j in rows[t-1]['released']:
                ax.add_patch(Rectangle((t-.48, j-.48), .96, .96,
                                       fill=False, edgecolor=ORANGE, lw=1.35))
    ax.axhline(5.5, lw=.8, color=MUTED)
    ax.tick_params(labelsize=8.2, pad=3)
    for i, tick in enumerate(ax.get_xticklabels()):
        if i > len(rows):
            tick.set_color('#94a9b2')
    for sp in ax.spines.values():
        sp.set_visible(True)
        sp.set_edgecolor(RULE)


def diff_panel(ax, rows, gaps, n, threshold, peak):
    lim = max(1.65*threshold, peak*1.15)
    compressed = peak > 4*threshold
    if compressed:
        ax.set_yscale('symlog', linthresh=threshold, base=10, linscale=.65)
        lim = peak*1.4
        ax.yaxis.set_minor_locator(NullLocator())
    ax.set(xlim=(.4, n+.6), ylim=(-lim, lim), xticks=np.arange(1,n+1))
    if len(rows) < n:
        ax.axvspan(len(rows)+.5, n+.6, color='#f6f8f9', lw=0)
    ax.axhspan(-threshold, threshold, color='#fbefdb', lw=0)
    for sign in (-1,1):
        ax.axhline(sign*threshold, ls='--', lw=.8, color=ORANGE)
    ax.axhline(0, color=MUTED, lw=.65)
    ticks = [0., threshold]
    if peak > 2*threshold:
        ticks.append(peak)
    vals = [-x for x in reversed(ticks[1:])] + ticks
    ax.set_yticks(vals, ['0' if x == 0 else (f'{x:.5f}' if abs(x) == threshold else f'{x:.3g}')
                         for x in vals])
    for t, (r, d) in enumerate(zip(rows, gaps), 1):
        if d is None:
            # A missing difference has no y-coordinate. Its cross sits above the axes.
            ax.text(t, 1.035, '×', ha='center', va='bottom', color=ACCENT,
                    fontsize=12, weight='bold', transform=ax.get_xaxis_transform())
            ax.axvspan(t-.32, t+.32, color='#f5d5cf', alpha=.7, lw=0)
            continue
        color = MAG if d >= 0 else '#ab4024'
        ax.vlines(t, 0, d, lw=2, color=color)
        moved = r['reason'] == 'updated'
        ax.plot(t, d, marker='o' if moved else 'D', ms=5.0, mec=color,
                mew=1.05, mfc=color if moved else 'white', clip_on=False)
    ax.tick_params(labelsize=8.2, pad=4)
    for i, tick in enumerate(ax.get_xticklabels()):
        if i >= len(rows):
            tick.set_color('#94a9b2')


def summary(method, rows, opened):
    # A confirmation uses both solves but deliberately leaves the center fixed.
    clauses = []
    for r in rows:
        if r['released']:
            names = '、'.join(NAMES[i].split()[-1] for i in r['released'])
            clauses.append(f"第 {r['t']} 轮后开放 {names}")
        elif r['action'] == 'no_candidate':
            clauses.append(f"第 {r['t']} 轮无合格候选")
        elif r['action'] == 'confirm':
            c = NAMES[r['candidate']].split()[-1]
            clauses.append(f"{c} 未通过确认")
    if not clauses:
        if method in ('A', 'N', 'F'):
            clauses.append('尚未到升阶节点')
        else:
            clauses.append('开放维数固定')
    dims = str(len(opened[0])) if opened[0] == opened[-1] else f'{len(opened[0])} → {len(opened[-1])}'
    return f'{dims} 维    ' + '，'.join(clauses)


def plot(root):
    groups, n, seed, threshold, zlim, peak = read_snapshot(root)
    norm = Normalize(-zlim, zlim)
    height = 2.51 + 2.76*len(groups)
    fig = plt.figure(figsize=(13.32, height), facecolor='white')
    _label(fig, .38, .34, '配对训练中的中心变化与两侧分差', 19.5, bold=True)
    _label(fig, 12.94, .36, f'双边 SPSA    /    种子 {seed}    /    {n} 轮预算',
           11, MAG, bold=True, align='right')
    _label(fig, .4, .80, 'A、F、D 每轮使用同一工况，工况随轮次变化。N 只用名义工况。分差来自每轮两个扰动端点，不能代表中心性能或收敛趋势。', 10.4, MUTED)
    _label(fig, .41, 1.25, '轮后归一化中心系数', 11.5, bold=True)
    _label(fig, 2.70, 1.25, '第 0 列为初始中心', 9, MUTED)
    bar = _panel(fig, 5.17, 1.18, 1.78, .13)
    bar.imshow(np.linspace(-zlim,zlim,257)[None,:], cmap=SCALE, aspect='auto', norm=norm)
    bar.set_axis_off()
    _label(fig, 5.07, 1.25, f'-{zlim:.1f}', 9, align='right')
    _label(fig, 7.04, 1.25, f'+{zlim:.1f}', 9)
    _label(fig, 8.04, 1.25, '配对分差  Q(+) − Q(−)  (mm/周期)', 11.3, bold=True)
    _label(fig, 12.94, 1.25, f'浅黄带  ±{threshold:.5f}', 9.5, ORANGE, align='right')
    for i, (method, (rows, z, opened, gaps)) in enumerate(groups.items()):
        top = 1.51 + 2.76*i
        _rule(fig, top)
        _label(fig, .42, top+.26, f'{method}    {METHODS[method]}', 11.5, MAG, True)
        _label(fig, 7.41, top+.26, summary(method, rows, opened), 9.6, MUTED, align='right')
        count = sum(r['reason']=='updated' for r in rows)
        weak = sum(r['weak'] is True for r in rows)
        missing = gaps.count(None)
        _label(fig, 8.04, top+.21, f'已记录 {len(rows)} / {n}    更新 {count}    弱分差 {weak}    缺分 {missing}', 9.4, MUTED)
        center_panel(_panel(fig, 1.15, top+.55, 6.26, 1.80), rows, z, opened, n, norm)
        diff_panel(_panel(fig, 8.46, top+.55, 4.48, 1.80), rows, gaps, n, threshold, peak)
    _rule(fig, height-.97)
    _label(fig, .42, height-.71, '横轴均为轮次。灰格短线表示未开放、中心为零，金框表示该轮结束后开放。空白列为待完成轮次。系数显示至小数点后两位。', 9.4, MUTED)
    note = '圆点为更新，空心菱形为有分差但未移动中心，叉号为配对缺分。弱分差仍可用于联合更新。'
    if peak > 4*threshold:
        note += '右图在浅黄带内用线性刻度，带外用对数刻度。'
    _label(fig, .42, height-.37, note, 9.4, MUTED)
    dest = root/'figures'/'training.png'
    dest.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(dest, dpi=160)
    plt.close(fig)
    print(dest)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('root', type=Path)
    plot(p.parse_args().root)
