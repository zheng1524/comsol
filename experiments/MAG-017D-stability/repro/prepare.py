"""Build a clean seven-run study from the immutable MAG-017A inputs and 017C mapper."""
from pathlib import Path
import sys,hashlib,json,csv,shutil,argparse,os
for var in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):os.environ[var]='1'
import numpy as np
ROOT=Path(__file__).resolve().parent
ROSTER=json.loads((ROOT/'roster.json').read_text())
def file_sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def mapped_sha(p):return hashlib.sha256(p.read_text(encoding='utf-8-sig').rstrip().encode()).hexdigest()
def dump(p,d):
    p.write_text(json.dumps(d,indent=2,allow_nan=False,default=lambda x:x.tolist()),encoding='utf-8')
def prepare(experiments,base):
    if not __debug__:raise RuntimeError('Do not disable mapping checks (-O)')
    base.mkdir(parents=True,exist_ok=False)
    c=base/'mapper';c.mkdir()
    a=experiments/'MAG-017A'/'preserved'
    inp=base/'MAG-017A'/'preserved'/'inputs';inp.mkdir(parents=True)
    for fn,sha in json.loads((ROOT/'mapper_sha.json').read_text()).items():
        original=experiments/'MAG-017C'/fn
        if mapped_sha(original)!=sha:raise ValueError('Not the pinned MAG-017C mapping code: '+fn)
        shutil.copyfile(original,c/fn)
    with (a/'plan_all.csv').open(encoding='utf-8-sig',newline='') as f:rows=list(csv.DictReader(f))
    sys.path.insert(0,str(c))
    import mapping as mod
    from build import geometry
    from compare_fixed import compare
    from timing import environment,rig_id
    seeds={};records={};checks=[];stats=[]
    for name,q in ROSTER.items():
        row,=[r for r in rows if r['run_id']==q['run_id']]
        assert row['id']==q['design_id'] and row['input_id']==q['input_id']
        item=row['id'];p=a/'inputs'
        r=mod.read(p/(item+'.json'))
        shutil.copyfile(p/(item+'.npz'),inp/(item+'.npz'))
        fields=mod.load(inp/(item+'.npz'))['a']
        assert fields.shape==(3,205,41,53) and np.isfinite(fields).all()
        assert [mod.sha(x) for x in fields]==r['hashes']==q['hashes']
        assert mod.digest([mod.CFG,r['hashes'],r['pose']])==row['geometry_key']==r['key']==q['geometry_key']
        pose=dict(r['pose'],angles=[float(row['angle1_deg']),float(row['angle2_deg'])])
        assert pose['angles']==q['angles'] and mod.digest([r['key'],pose])==q['input_id']
        assert (pose['angles']==r['pose']['angles'])==(row['native']=='True')
        centers=np.array([np.argwhere(f>0).mean(0)*mod.H+mod.LO for f in fields[1:]])
        order=sorted(range(2),key=lambda j:(centers[j,0],centers[j,2],j))
        assert order[0]+1==int(row['low_X_core'])==q['low_x']
        assert mod.digest([mod.CFG,r['hashes'],pose])==q['key']
        np.testing.assert_allclose(r['geometry']['cores'],q['cores'],atol=1e-6,rtol=0.)
        seeds[name[0]]=dict(id=name,row=row,pose=pose,geometry=r['geometry'],initial_id=q['input_id'])
    mod.put(mod.OUT/'seeds.json',seeds)
    for name,q in ROSTER.items():
        seed=seeds[name[0]];pose=seed['pose']
        fields=mod.load(inp/(q['design_id']+'.npz'))['a']
        geo=mod.inspect(pose,fields)
        if not geo['ok']:raise ValueError((name,geo.get('reason')))
        np.testing.assert_allclose(geo['cores'],q['cores'],atol=3e-6,rtol=0.)
        z=mod.save(name,pose,fields,geo,input_id=q['input_id'])
        assert z['key']==q['key']
        imp=mod.build(name,freeze=True)
        g=mod.mesh(name)
        g['battery_markers_mm'],g['pcb_markers_mm']=[x[::13] for x in mod.surfaces(pose)]
        g['shell_markers_mm']=mod.edge(fields[0])
        g['static_ok']=np.asarray(geo['ok'])
        pair=base/name;pair.mkdir()
        mesh=pair/'input.npz';record=pair/'mapping.json'
        np.savez_compressed(mesh,**g)
        mod.put(record,imp)
        v,r=geometry(mesh,record)
        assert r['angles_deg']==q['angles'] and r['key']==q['key']
        ref=q['ref017B']
        if ref:
            assert ref['vertices']==imp['vertices'] and ref['hexes']==imp['hexes'] and ref['key']==imp['key']
            for k in ('M_A_m','cm','phases'):np.testing.assert_allclose(ref[k],imp[k],atol=1e-6,rtol=0.)
        records[name]=dict(run_id=q['run_id'],key=q['key'],input_id=q['input_id'],mesh=file_sha(mesh),record=file_sha(record),
            table=r['table'],matches_prior_table=(ref['table']==r['table'] if ref else None))
        stats.append(compare(v,r));dump(base/'checked_so_far.json',records)
    assert records['B0']['table']==records['C0']['table']
    with (base/'static.csv').open('x',newline='',encoding='utf-8-sig') as f:
        writer=csv.DictWriter(f,fieldnames=list(stats[0]));writer.writeheader();writer.writerows(stats)
    dump(base/'inputs.json',dict(fixture=environment(),fixture_id=rig_id(),cases=records))
    print('PASS: seven mapped designs. Static only. No COMSOL launch.')
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--experiments',type=Path,required=True)
    b=p.parse_args()
    prepare(b.experiments.resolve(),ROOT/'local'/'prepared')
