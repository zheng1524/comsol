"""Optional MAG-017A nomination loader. No dynamics, no deletions.
Usage: python history17.py <experiments> --nominees nominations.csv
"""
from pathlib import Path
import argparse, csv, json
from copy import deepcopy
import prepare17 as base
import numpy as np

def read_csv(path):
    with open(path,encoding='utf-8-sig',newline='') as f:
        return list(csv.DictReader(f))

def extra_source(root,relative):
    root=Path(root).resolve()
    src=(root/relative).resolve()
    if (not src.is_relative_to(root) or src.suffix!='.json'
        or not src.with_suffix('.npz').resolve().is_relative_to(root)):
        raise ValueError('Use an input pair inside the experiments directory.')
    rec=base.read(src)
    with np.load(src.with_suffix('.npz'),allow_pickle=False) as fields:
        a=fields['a']
    if a.shape!=(3,205,41,53) or not np.isfinite(a).all():
        raise ValueError('Wrong shape or nonfinite design.')
    if rec['id']!=src.stem or [base.sha(np.ascontiguousarray(x).tobytes()) for x in a]!=rec['hashes']:
        raise ValueError('ID or field digest mismatch.')
    cfg=base.read(root/'MAG-016'/'config.json')
    key=base.sha(json.dumps([cfg,rec['hashes'],rec['pose']],sort_keys=True).encode())
    if key!=rec['key']:
        raise ValueError('The source does not bind to the pinned MAG-016 config. Audit before use.')
    if np.shape(rec['pose']['angles'])!=(2,) or not np.isfinite(rec['pose']['angles']).all():
        raise ValueError('Expected exactly one finite in-plane reference angle per core.')
    return rec,a

def load_case(root,row):
    if not row.get('source_json'):
        return base.load_case(root,row)
    rec,a=extra_source(root,row['source_json'])
    pose=deepcopy(rec['pose'])
    if (row['geometry_key']!=rec['key'] or row['id']!=rec['id']
        or [float(row['angle1_deg']),float(row['angle2_deg'])]!=pose['angles']
        or row['input_id']!=base.sha(json.dumps([rec['key'],pose],sort_keys=True).encode())):
        raise ValueError('Nomination no longer agrees with its pinned input.')
    return pose,a

def build(root,nominees):
    nominees=read_csv(nominees)
    if len(nominees)>4:raise ValueError('At most 4 additional history cases in this budget.')
    rows=base.build(root)
    for r in rows:
        r.update(source_json='',family='3163_019' if r['group']=='history' else r['id'],evidence='',reason='')
    if not nominees:return rows
    import seeds17 as sg
    tmp=sg.attach(Path(root)/'MAG-016')
    seen={r['geometry_key'] for r in rows}
    physical=set()
    def sig(rec):
        d=rec['pose']
        return (tuple(rec['hashes']),tuple(np.asarray(d['Q'],float).ravel()),tuple(d['tilt_deg']))
    for k in {r['id'] for r in rows}:physical.add(sig(base.source(root,k)[0]))
    for i,nom in enumerate(nominees,1):
        if any(not nom.get(f,'').strip() for f in ('source_json','family','evidence','reason')):
            raise ValueError('Every nomination needs source_json, family, evidence, reason.')
        rec,a=extra_source(root,nom['source_json'])
        if rec['key'] in seen or sig(rec) in physical:raise ValueError('Duplicate candidate: '+rec['id'])
        seen.add(rec['key']);physical.add(sig(rec))
        d=rec['pose'];g=sg.g.inspect(d,a)
        if not g['ok']:raise ValueError(f"{rec['id']}: geometry {g['reason']}")
        np.testing.assert_allclose(g['cores'],rec['geometry']['cores'],rtol=0,atol=1e-5)
        token=base.sha(json.dumps([rec['key'],d],sort_keys=True).encode())
        rows.append(dict(run_id=f'H{i:02d}_native',id=rec['id'],group='history',pair=0,mode='native',
            angle_source=rec['id'],angle1_deg=d['angles'][0],angle2_deg=d['angles'][1],
            low_X_core=base.orientations(rec,a)[0]+1,native=True,geometry_key=rec['key'],input_id=token,
            source_json=nom['source_json'],family=nom['family'],evidence=nom['evidence'],reason=nom['reason']))
    return rows

if __name__=='__main__':
    cmd=argparse.ArgumentParser()
    cmd.add_argument('experiments',type=Path)
    cmd.add_argument('--nominees',type=Path,default=Path('nominations.csv'))
    cmd.add_argument('--out',type=Path,default=Path('plan_all.csv'))
    args=cmd.parse_args()
    rows=build(args.experiments,args.nominees)
    if args.out.resolve() in (args.nominees.resolve(),(base.BASE/'plan.csv').resolve()):
        raise ValueError('Use a separate output file.')
    base.write_table(rows,args.out)
    for row in read_csv(args.out):load_case(args.experiments,row)
    print(f'{len(rows)} inputs reloaded, {len(rows)-26} additional nominations. No simulation run.')
