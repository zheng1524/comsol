"""Read only archived designs. Build the original 014/017A arrays in separate interpreters."""
import os, sys, json, csv, hashlib, shutil
from pathlib import Path
BASE=Path(__file__).resolve().parent
E=BASE.parent
L=E/'local'/'drivecheck'
A=E.parent/'MAG-017A'/'preserved'
def js(p):return json.loads(p.read_text(encoding='utf-8-sig'))
def rows(p):
    with p.open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def main(arch,names):
    old=arch=='014'
    src=Path(os.environ['DIAG14']) if old else A
    folder=L/arch;folder.mkdir(exist_ok=True,parents=True)
    files=['config.json','common.py','solid.py','geometry.py','material.py','mechanics.py']
    if not old:files+=['bind17.py','measure.py','plan_all.csv']
    for k in files:
        if not (folder/k).is_file():shutil.copyfile(src/k,folder/k)
        assert sha(src/k)==sha(folder/k)
    sys.path.insert(0,str(folder))
    import common as c
    from material import Grid
    import numpy as np
    from mechanics import arrays,DT,STRIDE,EXPLICIT,B0,G0
    assert DT==.024 and STRIDE==125 and not EXPLICIT and G0==.00981
    for name in names:
        if old:
            orig=Path(os.environ['DIAG13'])
            seeds={'O':'3163_019','A':'3163_019_A','B':'3163_019_B','P':'B1_projected','Q':'B2_projected','F':'B1_raw'}
            def reconstruct(tag):
                if tag.startswith('3163') or tag=='B1_projected':
                    # B1's sparse patch is local-only. Its full material fields are archived.
                    z=(orig if tag.startswith('3163') else src)/'next_start'/tag
                    rec=js(z/'manifest.json')
                    assert js(z/'physics.json')==c.CFG
                    f=list(c.load(z/'material.npz')['a'])
                    pose=rec['rigid']
                else:
                    path=src/'study/design'/(tag+'.json');rec=js(path)
                    pose,f=reconstruct(rec['parent'])
                    patch=c.load(path.with_suffix('.npz'))
                    for i,q in enumerate(f):
                        if str(i) in patch:q.flat[patch[f'idx{i}']]=patch[str(i)]
                    assert all(rec['z'][k]==pose[k] for k in pose)
                assert [hashlib.sha256(np.ascontiguousarray(x).tobytes()).hexdigest() for x in f]==rec['hashes']
                return pose,f
            tag=seeds[name];pose,fields=reconstruct(tag)
            m=Grid(pose,.52,fields)
            b=orig if name in ('O','B') else src
            rec=js(b/'study/runs'/(tag+'.json'))
            track=orig if name in ('O','A','B') else src
            with np.load(track/'study/tracks'/(tag+'.npz'),allow_pickle=False) as inp:cm=inp['cm']
            assert abs((cm[-1,0]-cm[160,0])/4-rec['outputs'][0])<1.e-8
            reference=rec['outputs']
            np.save(L/(name+'_ref.npy'),cm)
        else:
            import bind17
            seed=next(q for q in rows(E/'study/configuration/seeds.csv') if q['label']==name[0]+'0')
            tag=seed['run_id'];r=next(q for q in bind17.rows() if q['run_id']==tag)
            (folder/'inputs').mkdir(exist_ok=True)
            for key in set([r['angle_source'],r['id']]):
                for ext in ('.npz','.json'):
                    f=A/'inputs'/(key+ext)
                    if not (folder/'inputs'/f.name).exists():shutil.copyfile(f,folder/'inputs'/f.name)
                    assert sha(f)==sha(folder/'inputs'/f.name)
            m,info=bind17.build(r)
            raw=next(q for q in rows(A.parent/'study/results.csv') if q['run_id']==tag)
            assert info['model_id']==raw['model_id'] and raw['status']=='pass'
            reference=[float(raw['D'])]
            pose=m.design;fields=m.fields
            assert [hashlib.sha256(np.ascontiguousarray(x).tobytes()).hexdigest() for x in fields]==[seed[k+'_hash'] for k in ['body','core1','core2']]
            np.testing.assert_allclose(pose['angles'],json.loads(seed['angles_deg']),atol=1e-9,rtol=0)
            if name[1]!='0':
                tag={'H2':'H_P_002','C7':'C_S_007','C8':'C_S_008'}[name]
                rec=js(E/'study/design'/(tag+'.json'))
                assert rec['parent']==seed['label'] and rec['pose']['Q']==pose['Q']
                a0=np.array(fields,order='C',copy=True)
                patch=c.load(E/'study/patches'/(tag+'.npz'))
                a0.ravel()[patch['idx']]=patch['values']
                assert [c.sha(x) for x in a0]==rec['hashes']
                assert c.digest([c.CFG,rec['hashes'],rec['pose']])==rec['key']
                pose=rec['pose'];fields=a0;reference=[]
                m=Grid(pose,.52,fields,np.array(rec['geometry']['cores']))
        arr=(*arrays(m),m.x0,m.R0)
        sig=c.digest([hashlib.sha256(np.ascontiguousarray(x).tobytes()).hexdigest() if isinstance(x,np.ndarray) else x for x in arr])
        if not old and reference:assert sig==info['model_id']
        meta=dict(name=name,tag=tag,source=arch,grid=sig,cells=len(m.cells),mass_mg=m.total,
           surfaces=[hashlib.sha256(np.ascontiguousarray(x).tobytes()).hexdigest() for x in fields],angles=pose['angles'][:2],old_outputs=reference,
           module_sha={f:sha(folder/f) for f in files},volume_mm3=m.V.sum(0))
        c.put(BASE/'inputs'/(name+'.json'),meta)
        np.savez(L/(name+'.npz'),*arr)
        print(name,tag,sig[:10],round(m.total,5),'old D',reference[:1],flush=True)
if __name__=='__main__':
    assert __debug__ and sys.argv[1] in ('014','017A')
    main(sys.argv[1],sys.argv[2:])
