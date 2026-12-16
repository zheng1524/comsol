"""Draw undeformed profiles and the saved COMSOL solution at its native phases."""
import argparse
from pathlib import Path

import matplotlib

matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection, PolyCollection
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle
from matplotlib.ticker import MaxNLocator
import numpy as np

from geometry import audit, profiles, L, W, COVER, TARGET


INK, MUTED, RULE = '#113446', '#466575', '#d5e1e5'
SOFT, MAG, BAT, PCB = '#c2e1e9', '#145971', '#f3b955', '#b85230'
ACCENT, PURPLE, TEAL = '#ba4130', '#5d59a1', '#08766f'
COLORS = np.array([SOFT, MAG, BAT, PCB])
plt.rcParams.update({
    'font.family': 'sans-serif',
    'font.sans-serif': ['Microsoft YaHei', 'Noto Sans CJK SC', 'SimHei', 'DejaVu Sans'],
    'axes.unicode_minus': False, 'font.size': 10, 'text.color': INK,
    'xtick.color': MUTED, 'ytick.color': MUTED, 'axes.edgecolor': RULE,
    'axes.labelcolor': MUTED, 'axes.spines.top': False, 'axes.spines.right': False,
    'xtick.major.size': 0, 'ytick.major.size': 0, 'axes.formatter.useoffset': False,
})
DPI = 170


def _panel(fig, x, y, w, h):
    """Place panel in inches from the upper left."""
    width, height = fig.get_size_inches()
    return fig.add_axes((x / width, 1-(y+h)/height, w / width, h / height))


def _label(fig, x, y, s, size=10, color=INK, bold=False, align='left'):
    width, height = fig.get_size_inches()
    fig.text(x/width, 1-y/height, s, fontsize=size, color=color,
             weight='bold' if bold else 'normal', va='center', ha=align)


def _rule(fig, y):
    width, height = fig.get_size_inches()
    fig.add_artist(Line2D([.38 / width, 1-.38 / width], [1-y/height]*2,
                          color=RULE, lw=.8, transform=fig.transFigure))


def _legend(fig, y, mass):
    width, height = fig.get_size_inches()
    x = .42
    for color, name, volume in zip(COLORS, ['软材', '磁材', '电池', 'PCB'], TARGET.values()):
        fig.add_artist(Rectangle((x/width, 1-(y+.065)/height), .19/width, .13/height,
                                 fc=color, transform=fig.transFigure))
        _label(fig, x+.27, y, f'{name} {volume:g} mm³')
        x += 1.64
    _label(fig, x, y, f'整机名义质量 {mass:.1f} mg', color=MUTED)
    _label(fig, width-.42, y, '红点为整机质心', color=MUTED, align='right')


def _marker(ax, x, y, size=39):
    ax.scatter(x, y, s=size, color=ACCENT, edgecolors='white',
               linewidths=1.1, zorder=8)


def _thickness(values):
    a, b = (f'{v:.3f}' for v in [values.min(), values.max()])
    return f'{a} mm' if a == b else f'{a} – {b} mm'


def _displacement(value):
    if value == 0.:
        return '0.0000'
    return f'{value:+.1e}' if abs(value) < 5.e-5 else f'{value:+.4f}'


def designs(cases, path):
    """Compare analytic sections on the same absolute millimetre scale."""
    records = []
    x = np.linspace(0., L, 1201)
    for name, z, A in cases:
        info = audit(z, A)
        if not info['feasible']:
            raise ValueError(f'Invalid design {name}: {info["reasons"]}')
        records.append((name, info, profiles(z, x, A)))
    ymax = max(5., np.ceil(max(np.max(p[3]) for _, _, p in records)*2)/2)
    plot_h = 8.21 * (ymax+.16) / (L+.34)
    block_h = plot_h + .81
    fig = plt.figure(figsize=(13.1, 1.99+len(records)*block_h), facecolor='white')
    _label(fig, .4, .36, '连续磁层与带载身体', 20, bold=True)
    _label(fig, 12.68, .37, '未变形剖面    /    长 %.0f mm    面外厚 %.0f mm' % (L, W),
           11, MUTED, align='right')
    _legend(fig, .91, records[0][1]['total_mass_mg'])
    for i, (name, info, (lo, a, b, hi, theta)) in enumerate(records):
        y = 1.24 + i*block_h
        _rule(fig, y)
        ax = _panel(fig, .73, y+.26, 8.21, plot_h)
        ax.set(xlim=(-.17, L+.17), ylim=(-.16, ymax), aspect='equal',
               xticks=np.arange(0, L+1, 4), yticks=np.arange(0, ymax+.01, 2))
        ax.set_ylabel('Y  (mm)', labelpad=1)
        ax.tick_params(labelsize=9)
        ax.fill_between(x, lo, hi, color=SOFT, edgecolor=INK, lw=.72)
        ax.fill_between(x, a, b, color=MAG, lw=0)
        for j, (cx, cy, w, h) in enumerate(info['modules_mm']):
            ax.add_patch(Rectangle((cx-w/2, cy-h/2), w, h, ec=INK,
                                   lw=.65, fc=(BAT, PCB)[j]))
            ax.text(cx, cy, ('电池', 'PCB')[j], color=(INK, 'white')[j],
                    fontsize=9.5, weight='bold', va='center', ha='center')
        idx = np.arange(48, len(x)-1, 69)  # center an arrow on x = 12 mm
        span = np.minimum(.92, .81*(b-a)[idx])
        ax.quiver(x[idx], ((a+b)/2)[idx], span*np.cos(theta[idx]), span*np.sin(theta[idx]),
                  angles='xy', scale_units='xy', scale=1, pivot='middle', color='white',
                  width=.0044, headwidth=3.3, headlength=3.5, headaxislength=3.2)
        _marker(ax, *info['com_mm'])
        _label(fig, 4.84, y+plot_h+.65, 'X  (mm)', 9, MUTED, align='center')
        _label(fig, 9.38, y+.39, name, min(14, 325/max(1, len(name))), MAG, bold=True)
        angle = np.rad2deg(theta[[0, len(x)//2, -1]])
        bx, px = [m[0] for m in info['modules_mm']]
        terms = [('磁层厚度', _thickness(b-a)),
                 ('身体厚度', _thickness(hi-lo)),
                 ('模块中心 X', f'{bx:.3f}  /  {px:.3f} mm'),
                 ('充磁角', '  /  '.join(f'{v:.1f}°' for v in angle))]
        for j, (k, v) in enumerate(terms):
            _label(fig, 9.38, y+.87+j*.365, k, 9.6, MUTED)
            _label(fig, 12.68, y+.87+j*.365, v, 9.6, align='right')
    _rule(fig, 1.25 + len(records)*block_h)
    _label(fig, .42, fig.get_figheight()-.37,
           f'磁层延伸到两端，顶部覆层 {COVER:.2f} mm。白箭头为参考充磁方向，角度从 +X 逆时针计，依次取左端、中点和右端。模块按电池、PCB 排列。', 9.7, MUTED)
    fig.savefig(path, dpi=DPI)
    plt.close(fig)


def _edges(cells, kind):
    """Suppress interior mesh lines, keeping outer and material boundaries."""
    first = {}
    for quad, k in zip(cells, kind):
        for a, b in zip(quad, np.roll(quad, -1)):
            edge = min(a, b), max(a, b)
            if edge in first and first[edge] == k:
                del first[edge]
            else:
                first[edge] = k
    return np.array(list(first))


def _snapshot(ax, xy, cells, colors, edges, com, limits, small=False):
    ax.set(xlim=limits[:2], ylim=limits[2:], aspect='equal')
    ax.set_axis_off()
    ax.axhspan(limits[2], 0., color='#edf3f5', lw=0)
    ax.axhline(0., color='#78909c', lw=.65)
    ax.add_collection(PolyCollection(xy[cells], facecolors=colors, edgecolors='face',
                                     linewidths=.22, antialiased=False))
    ax.add_collection(LineCollection(xy[edges], colors=INK, linewidths=.37 if small else .48))
    _marker(ax, *com, size=16 if small else 28)


def _limits(xy):
    return [xy[..., 0].min()-.38, xy[..., 0].max()+.38,
            min(-.2, xy[..., 1].min()-.06), xy[..., 1].max()+.14]


def _trace(ax, cycle, values, color, title, n, last=False):
    ax.axvspan(0, 2, color='#eff2f5', lw=0)
    ax.axvspan(2, 4, color='#f8f1e6', lw=0)
    ax.grid(axis='y', lw=.55, color=RULE)
    ax.axvline(4, lw=.85, color=MUTED, ls=':')
    ax.plot(cycle, values, color=color, lw=1.35)
    ax.yaxis.set_major_locator(MaxNLocator(4, min_n_ticks=3))
    ax.set_xticks(np.arange(0, n+1, 1 if n <= 10 else 2))
    ax.set_xlim(0, n)
    ax.tick_params(labelsize=8.3, labelbottom=last)
    ax.set_title(title, fontsize=10, loc='left', pad=5, weight='bold', color=color)
    if last:
        ax.set_xlabel('时间  t / T', fontsize=9, labelpad=2)


def motion(name, d, path):
    """All coordinates and forces are from stored states, without phase interpolation."""
    fpc, period = int(d['fpc']), float(d['period'])
    xyz, com, force, arch = [np.asarray(d[k]) for k in ('xy', 'com', 'normal', 'arch')]
    tau = d['t']/period
    n, remainder = divmod(len(tau)-1, fpc)
    cells, kind = d['cells'].astype(int), d['kind'].astype(int)
    if (remainder or n <= 4 or fpc % 4 or
            not np.allclose(tau, np.arange(len(tau))/fpc, rtol=1.e-7, atol=1.e-8) or
            xyz.shape[0] != len(tau) or com.shape != (len(tau), 2) or
            force.shape != (len(tau), 2) or arch.shape != tau.shape or
            not all(np.isfinite(a).all() for a in (xyz, com, force, arch)) or
            cells.shape != (len(kind), 4) or not np.array_equal(np.unique(kind), [1,2,3,4])):
        raise ValueError(f'{name}: expected complete quarter-cycle-resolved robot solution')
    edges, colors = _edges(cells, kind), COLORS[kind-1]
    mass = audit(d['z'], float(d['A']))['total_mass_mg']
    weight = (float(d['data'][0,1])*W*.001 if 'data' in d else 1.e-6*mass)*9.81
    normal = force.sum(axis=1)
    ratio = np.divide(force[1:,1]+force[:-1,1], normal[1:]+normal[:-1],
                      out=np.full(len(tau)-1, np.nan),
                      where=(normal[1:]+normal[:-1]) >= 2.e-4*weight)
    dx = com[:,0]-com[4*fpc,0]
    phases = np.unique(np.rint(np.linspace(4,n,min(n-3,5))).astype(int))*fpc
    quarters = 4*fpc + np.arange(4)*(fpc//4)
    limits = _limits(xyz[np.r_[phases, quarters]])
    fig = plt.figure(figsize=(13.1, 10.55), facecolor='white')
    _label(fig, .4, .36, '带载运动与地面支撑', 20, bold=True)
    _label(fig, 12.68, .36, f'COMSOL    /    {name}    /    T = {period*1000:g} ms', 11, MAG,
           bold=True, align='right')
    _legend(fig, .91, mass)
    _rule(fig, 1.24)
    _label(fig, .42, 1.56, '同相位剖面', 12, bold=True)
    _label(fig, 6.27, 1.56, f'计分 {n-4} 周期    水平净位移 {_displacement(dx[-1])} mm',
           10.3, MAG, align='right')
    _label(fig, 6.83, 1.56, '全程记录', 12, bold=True)
    _label(fig, 12.68, 1.56, '灰底为沉降，浅黄为预热，白底为计分', 10, MUTED, align='right')
    row = 5.75 / len(phases)
    for i, j in enumerate(phases):
        y = 1.87+i*row
        ax = _panel(fig, 1.19, y, 5.10, row-.15)
        _snapshot(ax, xyz[j], cells, colors, edges, com[j], limits)
        cy = y+.5*(row-.15)
        _label(fig, .74, cy-.12, f'{j//fpc} T', 10.5, MAG, True, 'center')
        _label(fig, .74, cy+.125, _displacement(dx[j]), 8.2, MUTED, align='center')
    _label(fig, .42, 7.74, '左列数字为相对 4 T 时整机质心的水平位移，单位 mm。', 9, MUTED)
    charts = [
        ('质心水平位移  (mm)', tau, dx, MAG),
        ('拱高  (mm)', tau, arch, PURPLE),
        ('前半身法向冲量占比  (%)', (tau[1:]+tau[:-1])*.5, ratio*100, ACCENT),
        ('总支撑力  (mN)', tau, normal*1000, TEAL),
    ]
    for i, (title, x, values, color) in enumerate(charts):
        ax = _panel(fig, 7.17, 2.15+i*1.445, 5.45, .95)
        _trace(ax, x, values, color, title, n, last=i==3)
        if i in [0,1] and np.ptp(values) < .002:
            center = .5*(values.min()+values.max())
            ax.set_ylim(center-.0011, center+.0011)
        if i == 0:
            ax.scatter(tau[phases], dx[phases], c=ACCENT, s=18,
                       ec='white', linewidth=.6, zorder=4, clip_on=False)
        elif i == 2:
            ax.set_ylim(-3, 103)
            ax.set_yticks([0,40,60,100])
            for k in (40,60):
                ax.axhline(k, lw=.8, color=ACCENT, ls='--', alpha=.5)
        elif i == 3:
            ax.axhline(weight*1.e3, lw=.9, color=INK, ls='--')
            ax.set_ylim(bottom=0)
    _rule(fig, 8.08)
    _label(fig, .42, 8.38, '首个计分周期', 12, bold=True)
    _label(fig, 12.68, 8.38, '四个保存相位，坐标等比例，无变形放大', 10, MUTED, align='right')
    for i, j in enumerate(quarters):
        x = .42+i*3.11
        ax = _panel(fig, x, 8.68, 2.9, .79)
        _snapshot(ax, xyz[j], cells, colors, edges, com[j], limits, small=True)
        _label(fig, x+1.45, 9.6, f't / T = {tau[j]:.2f}', 9, MAG, align='center')
    _rule(fig, 9.88)
    _label(fig, .42, 10.19,
           '前部占比用相邻采样点的梯形积分计算，近零支撑区间留空。横向红虚线标出 40% 与 60%，深色横虚线标出整机重力。', 9.7, MUTED)
    fig.savefig(path, dpi=DPI)
    plt.close(fig)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('root', type=Path)
    p.add_argument('ids', nargs='+')
    args = p.parse_args()
    dest = args.root / 'figures'
    dest.mkdir(parents=True, exist_ok=True)
    cases = []
    for name in args.ids:
        if Path(name).name != name or name.lower() == 'designs':
            raise ValueError('Expected an evaluation ID, excluding the reserved name designs')
        with np.load(args.root / 'raw' / f'{name}.npz', allow_pickle=False) as d:
            cases.append((name, d['z'], float(d['A'])))
            motion(name, d, dest/f'{name}.png')
    designs(cases, dest / 'designs.png')


if __name__ == '__main__':
    main()
