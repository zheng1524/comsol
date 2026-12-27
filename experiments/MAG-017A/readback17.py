"""Independent selection recovery. Only the local preserved subtree may supply input or evidence."""
import sys,os,hashlib,json
from pathlib import Path
here=Path(__file__).resolve().parent
base=here/'preserved'
os.chdir(base)
sys.path.insert(0,str(base))
from score17 import *
from tools.edge17 import expanded,rebind
from concurrent.futures import ThreadPoolExecutor
def files():
    return sorted(p for p in ROOT.rglob('*') if p.is_file() and not set(p.relative_to(ROOT).parts)&{'local','__pycache__'} and p.name!='manifest.sha256')
def verify_record(r):
    m,b=rebind(r) if r['run_id'] in read(OUT/'charges.json').get('edge_tests',{}) else build(r)
    k=r['run_id'];x=read(OUT/'results'/(k+'.json'))
    assert b['model_id']==x['model_id'] and b['input_id']==x['input_id']
    assert abs((b['core1_deg']-float(r['angle1_deg'])+180)%360-180)<1.e-9
    assert abs((b['core2_deg']-float(r['angle2_deg'])+180)%360-180)<1.e-9
    f=OUT/('tracks' if 'D' in x else 'partial')/(k+'.npz')
    with np.load(f,allow_pickle=False) as y:
        assert np.array_equal(y['mass'],m.mass) and np.array_equal(y['ids'],m.ids)
        if 'D' in x:
            assert len(y['cm'])==321 and filehash(f)==x['track_sha']
            check=grade(y['cm'],y['R'],y['stats'],y['load'],y['slip'],read(ROOT/'rules.json'))
            assert digest(check)==digest({k:x[k] for k in check})
        else:
            assert len(y['cm'])<321 and 'failure_step' in x
    return dict(run_id=k,id=r['id'],input_id=x['input_id'],model_id=x['model_id'],
        angle1=b['core1_deg'],angle2=b['core2_deg'],V1=b['core1_mm3'],V2=b['core2_mm3'],mass_mg=b['mg'],track=filehash(f))
def check(stage):
    assert ROOT==base
    selected=read(OUT/'selection.json')
    book=read(OUT/'charges.json')
    ver=versions()
    for k in ('parent','config','criteria','code','plan'):assert ver[k]==book['version'][k]
    manifest=ROOT/'manifest.sha256'
    body=''.join(filehash(p)+'  '+p.relative_to(ROOT).as_posix()+'\n' for p in files())
    if stage=='before' and not manifest.exists():write(manifest,body)
    assert manifest.read_text(encoding='utf-8')==body
    plan=rows()+expanded()
    with ThreadPoolExecutor(2) as pool: checks=list(pool.map(verify_record,plan))
    ids={r['run_id'] for r in checks}
    assert all(k in ids for k in selected['recommended']+selected['reserves']+selected['controls'])
    audit=dict(at=now(),stage=stage,manifest_sha256=filehash(manifest),files=len(files()),designs=len({u['id'] for u in checks}),
        records=len(checks),fingerprint=digest(checks),selected=selected['recommended'],passed=True)
    if stage=='before':table('../../study/rebuilt',checks)
    if stage=='after':
        t=read(here/'study'/'readback_before.json')
        for k in ('manifest_sha256','files','fingerprint','selected'):assert t[k]==audit[k]
    if stage in ['before','after']:put(here/'study'/('readback_'+stage+'.json'),audit)
    print(json.dumps(audit,ensure_ascii=False))
if __name__=='__main__':check(sys.argv[1] if len(sys.argv)>1 else 'verify')
