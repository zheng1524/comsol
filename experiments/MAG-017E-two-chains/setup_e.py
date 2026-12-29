"""Prepare an independent 017E mapper. Reuse the original 017D lattices and seed records."""
from paths_e import *
import shutil
def same(src,dst):
    dst.parent.mkdir(parents=True,exist_ok=True)
    if not dst.exists():shutil.copyfile(src,dst)
    assert sha_file(src)==sha_file(dst),str(dst)
def setup():
    parent=D/'local/prepared/mapper'
    plan,ip=check_core()
    original=load_json(D/'mapper_sha.json')
    resources={}
    for f in [*original,'pullback.py','shape.py','surface.py','material_change.py']:
        if f in original:
            p=parent/f
            assert hashlib.sha256(p.read_text(encoding='utf-8-sig').rstrip().encode()).hexdigest()==original[f]
        else:p=C/f
        same(p,WORK/f)
        resources[f]=sha_file(p)
    same(parent/'study/seeds.json',WORK/'study/seeds.json')
    seeds=load_json(WORK/'study/seeds.json')
    for label,rec in ip.items():
        seed=seeds[label[0]]
        assert seed['id']==label and seed['initial_id']==rec['input_id']
        a=seed['row']['id']+'.npz'
        same(E.parent/'MAG-017A/preserved/inputs'/a,L/'MAG-017A/preserved/inputs'/a)
        for f in ('design/'+label+'.json','imports/'+label+'.json','lattice/'+label[0]+'.npz'):
            same(parent/'study'/f,WORK/'study'/f)
        same(D/'local/prepared'/label/'input.npz',WORK/'local'/(label+'_mesh.npz'))
    sys.path.insert(0,str(WORK))
    import mapping as m
    assert m.ROOT==WORK
    rows=[]
    for label,rec in ip.items():
        pose,fields,r=m.restore(label)
        mesh=m.mesh(label)
        imp=m.read(WORK/'study/imports'/(label+'.json'))
        assert r['key']==rec['key'] and m.sha(mesh['tb'])==rec['table']
        assert np.all(mesh['static_ok'])
        assert imp['mesh']==sha_file(m.lattice(label))
        rows.append(dict(label=label,key=r['key'],run_id=rec['run_id'],table=rec['table'],
            lattice=imp['mesh'],M_A_m=mesh['M'],body_hash=r['hashes'][0],core1_hash=r['hashes'][1],
            core2_hash=r['hashes'][2],angles_deg=pose['angles'],min_gap_mm=r['geometry']['min_gap'],
            mass_mg=imp['mg'],cores_mm3=r['geometry']['cores'],n_nodes=len(mesh['x']),n_elements=len(mesh['e'])))
    dump(S/'configuration'/'mapper.json',resources)
    csv_file(S/'configuration'/'seeds.csv',rows)
    for filename in ['policy.json','plan.json','plan.sha.json','prepared/inputs.json','layout.csv','prepared/static.csv']:
        same(D/'local'/filename,S/'configuration'/Path(filename).name)
    for filename in ['limits.json','roster.json']:
        same(D/filename,S/'configuration'/filename)
    same(D/'local/B0_direct_017e.json',S/'screen'/'B0_direct.json')
    print('OK preserved',len(rows),'lattices, seed keys and tables')
if __name__=='__main__':setup()
