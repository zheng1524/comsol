"""Finalize the specific completed campaign from its portable evidence. No native solves."""
from pathlib import Path
import sys,os,argparse,re
os.environ['OPENBLAS_NUM_THREADS']='1'
DIR=Path(__file__).resolve().parent
sys.path.insert(0,str(DIR.parent))
from native import HOME,OUT,read,digest,put,Exclusive,np
from audit import table
from tables import csvfile,core_rows
from acceptance.derive import verification,csvrows
from acceptance.molds import generate as make_tools

def md(header,rows):
    return '\n'.join(['|'+'|'.join(header)+'|','|---|'+'---:|'*(len(header)-1)]+['|'+'|'.join(map(str,r))+'|' for r in rows])
def pm(x):return '0' if not x else f'{x:+.7g}'
def xy(pair):return '('+', '.join(f'{n:.6g}' for n in pair)+')'
def degrees(arr):return ' / '.join('%d°'%n for n in arr)
def results(tab,diff,updates):
    tool=read(OUT/'tooling.json')['plans']
    kk=(1,2,3)
    chips=[];machine=[]
    for p in tool:
        k=p['k'];s=p['stats'];d=p['after']
        for c in core_rows(f'O-K{k}',d):
            chips.append([f"{k} 芯 · {c['core']}",f"{c['X']:.2f} / {c['Y']:.2f}",
             f"{c['volume']:.0f} / {100*c['share']:.0f}%",f"{c['length']:.2f} / {c['base_thickness']:.3f} / {c['center_thickness']:.5f}",
             f"{c['stop_mm']:.2f} / {round(c['stop_mm']/.05)}",f"{c['angle_deg']}°",xy([c['mx'],c['my']])])
        machine.append([f'{k} 芯',xy(s['mag_cm']),xy(s['cm']),xy(s['net']),f"{s['ratio']:.5f} / {s['net_deg']:.1f}°",f"{len(set(d['n']))} / {k}"])
    mapping={'CORES':md(['机型 · 芯号','X / Y','体积 / 占比','长 / 直段厚 / 中心厚','单侧挡块 / 格数','磁向','磁矩 (X, Y)'],chips)
                +'\n\n'+md(['机型','磁材质心','整机质心','净磁矩','净模比 / 方向','角度种数 / 芯定位次数'],machine)}
    def cell(name):
        if name not in tab:
            assert name in ['B1-A','A-K1']
            return '不设'
        r=tab[name]
        assert not r['stable']
        return f"{r['S']:+.8f} / {r['R']:.8f}"
    mapping['SCORES']=md(['芯数','B-P','B-A','R','P','A','O','I 数字对照'],[[k,cell(f'B{k}-P'),cell(f'B{k}-A')]+[cell(f'{q}-K{k}') for q in 'RPAOI'] for k in kk])
    D={(r['left'],r['right']):r for r in diff}
    decomposition=[]
    for k in kk:
        b=f'B{k}-P';r,p,o,i=[f'{a}-K{k}' for a in 'RPOI']
        decomposition.append([k]+[pm(D[a,s]['d0']) for a,s in [(r,b),(p,r),(o,p),(o,b),(i,o)]])
    mapping['DECOMPOSE']=md(['芯数','R−B','P−R','O−P','O−B','I−O'],decomposition)
    mapping['DIFFS']=md(['配对','名义','身长/周期','减步','加密','判定'],
        [[r['left']+' − '+r['right'],*[pm(r[c]) for c in ('d0','body_lengths','dt','dh')],r['status'].replace('本轮数值复核','')] for r in diff if r['dt'] is not None])
    mapping['FRICTION']=md(['O 方案','μ=0.18','μ=0.35','μ=0.55','三者最小','有无反转','稳定 / 有效 / 计划'],
        [[r['k']+' 芯',*[pm(float(r[name])) for name in ('low','nominal','high','min3')],'无' if r['reversal']=='False' else '有',
           f"{r['stable']} / {r['valid']} / {r['planned']}"] for r in csvrows('friction.csv')])
    rows=[]
    for i in range(1,9):
        selected=[r for r in updates if r['i']==i];lab=selected[0]['label'];r=selected[0]['r']
        angles='，'.join(degrees(row['end_angle']) for row in selected) if lab[0]=='A' else '角度不变'
        rows.append([f'{i} · {lab}',f'{r:.5f}' if lab[0]=='G' else str(r)+' 格',*[pm(row['D']) for row in selected],angles])
    mapping['TRAIN']=md(['轮次','半径','1 芯差分','2 芯差分','3 芯差分','更新后角度，依次为 1、2、3 芯'],rows)
    mapping['ROUNDING']=md(['机型 · 芯','I 的 X / Y','共模重算 X','实际 X / Y','I 体积 → 实际体积'],
        [[f"{row['k']} 芯 · {row['chip']}",f"{float(row['x_I']):.5f} / {float(row['y_I']):.5f}",
          f"{float(row['x_rebuilt']):.5f}",f"{float(row['x']):.2f} / {float(row['y']):.2f}",
          f"{float(row['V_I']):.5f} → {float(row['V']):.0f}"] for row in csvrows('projection.csv')])
    mesh={row['slot_id']:row for row in csvrows('independent.csv')}
    def m(k,s):
        t=mesh[f'O-K{k}'+s]
        return f"{t['nx']}×{t['ny']} / {t['dof']}"
    mapping['MESH']=md(['共用实体','名义及减步 列×排 / 自由度','加密 列×排 / 自由度','O 底边最大水平跨度 mm，名义 → 加密'],
          [[str(k)+' 芯',m(k,''),m(k,'-fine'),' → '.join(f"{float(mesh[f'O-K{k}'+s]['dx_bottom_max_mm']):.4f}" for s in ('','-fine'))] for k in kk])
    contact=[]
    for k in kk:
        for g in ('PO' if k==1 else 'PAO'):
            key=f'{g}-K{k}';r=tab[key]
            with np.load(OUT/'compressed'/r['trace']) as a:
                nodes=a['nodes'][:2*r['nx']+1,0]
                x=np.interp(np.arange(4*r['nx']+1)/2,np.arange(len(nodes)),nodes)
                span=np.trapezoid(a['touch'][420:].astype(float),x,axis=1)/24
                contact.append(dict(name=key,min_touch=span.min(),max_touch=span.max(),min_half_mN=1000*a['contact'][420:,:2].min(),
                       arch_variation_um=1000*np.ptp(a['arch'][420:]),cm_range_um=1000*np.ptp(a['cm'][420:,0]),
                       peak_at_X_min_mm=min(a['peak_x'][420:]),peak_at_X_max_mm=max(a['peak_x'][420:])))
    csvfile('last_cycle.csv',contact)
    mapping['CONTACT']=md(['末周期','底边接触长度占比','两侧支撑最小值 mN','中线高差变幅 µm','质心 X 极差 µm'],
       [[r['name'],f"{100*r['min_touch']:.1f}–{100*r['max_touch']:.1f}%",f"{r['min_half_mN']:.3f}",
       f"{r['arch_variation_um']:.3f}",f"{r['cm_range_um']:.3f}"] for r in contact])
    text=(DIR/'summary.md.in').read_text('utf8')
    for key,value in mapping.items():
        assert text.count('@'+key+'@')==1
        text=text.replace('@'+key+'@',value)
    assert not re.search(r'@[A-Z]+@',text)
    put(HOME/'README.md',text)
def main(plots):
    assert digest(OUT/'protocol.json')=='3e5d747c4e560f9f541fc698667791cfff0650632328cb3f19695bcfa581dcb2'
    tab=table()
    diff,updates,meta=verification(tab)
    if plots:
        import plots as charts
        from acceptance.graphics import generate
        p=read(OUT/'tooling.json')
        charts.checks_figure(tab);charts.assembly(p['plans']);charts.dynamics(tab);charts.tooling(p)
        generate(tab,diff,updates)
    make_tools()
    put(HOME/'manufacturing'/'README.md',(DIR/'tooling.md').read_text('utf-8'))
    results(tab,diff,updates)
    for f in [HOME/'README.md',HOME/'manufacturing'/'README.md']:
        for url in re.findall(r'\]\(([^)]+)\)',f.read_text('utf-8')):
            if not url.startswith(('https://','http://')):assert (f.parent/url).exists(),url
    print('PASS:',meta['accepted'],'solved,',meta['training_pairs'],'pairs,',meta['pair_checks'],'controlled comparisons')
if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--plots',action='store_true',help='rebuild all plots including the original phase views')
    with Exclusive():main(parser.parse_args().plots)
