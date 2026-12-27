"""Static material mapping using the pinned MAG-016 sources in a private temporary folder.
No COMSOL execution. Each independent root gets its own active lattice and target volumes.
"""
import argparse,sys,csv
from pathlib import Path
import seeds17 as sg
import numpy as np

def run(src,folder,out):
    tmp=sg.attach(src)
    work=Path(tmp.name)
    g=sg.g
    text=(sg.reference/'mapping.py').read_text(encoding='utf-8-sig')
    replace="np.array(restore('S00')[2]['geometry']['cores']) if name!='S00' else np.array(r['geometry']['cores'])"
    if text.count(replace)!=1:raise ValueError('Unexpected source. Use the exact MAG-016 commit.')
    text=text.replace(replace,"np.array(r['geometry']['cores'])")
    (work/'map_init17.py').write_text(text,encoding='utf-8')
    import map_init17 as mat
    rows=[]
    for npz in sorted(folder.glob('*.npz')):
        key=npz.stem
        d,a,geo=sg.readseed(folder,key)
        record=g.read(npz.with_suffix('.json'))
        assert key==record['id']
        def restore(name):
            assert name==key
            return d,a,record
        mat.restore=restore
        mat.FIXED=work/key/'lattice.npz'
        meta=mat.build(key,freeze=True)
        np.testing.assert_allclose(meta['phases'][:3],[10400,*geo['cores']],atol=.001,rtol=0)
        assert abs(meta['mg']-17682.8)<.01
        mid=np.array([np.argwhere(f>0).mean(0)*g.H+g.LO for f in a[1:]])
        row=dict(id=key,root=d['seed'],length_mm=geo['spans'][0],height_mm=geo['spans'][1],width_mm=geo['spans'][2],
                 sampled_gap_mm=geo['min_gap'],silicone_mm3=geo['gel'],core1_mm3=geo['cores'][0],core2_mm3=geo['cores'][1],
                 mapped1_mm3=meta['phases'][1],mapped2_mm3=meta['phases'][2],mass_mg=meta['mg'],
                 core1_X_mm=mid[0,0],core2_X_mm=mid[1,0],core1_Z_mm=mid[0,2],core2_Z_mm=mid[1,2],
                 theta1_deg=d['angles'][0],theta2_deg=d['angles'][1],pcb_X_mm=d['Q'][1][0],battery_X_mm=d['Q'][0][0],
                 hexes=meta['hexes'],rel_inertia_error=meta['relative_inertia'],state='static_only')
        rows.append(row)
    if not rows:raise ValueError('empty folder')
    with out.open('w',encoding='utf-8-sig',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]))
        w.writeheader();w.writerows(rows)
if __name__=='__main__':
    arg=argparse.ArgumentParser()
    arg.add_argument('mag016')
    arg.add_argument('--in-dir',type=Path,default=Path('design'))
    arg.add_argument('--out',type=Path,default=Path('static.csv'))
    opt=arg.parse_args()
    run(opt.mag016,opt.in_dir,opt.out)
