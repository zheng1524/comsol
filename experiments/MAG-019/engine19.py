"""Reuse the MAG-018 COMSOL assembly, mesh, batch driver and output audit in isolated directories."""
from pathlib import Path
import os,sys,copy,json,functools,time
HERE=Path(__file__).resolve().parent
OLD=HERE.parent/'MAG-018'
sys.path.insert(0,str(OLD))
import mesh18 as mesh, native18 as batch, observe18 as obs
from base18 import sh,read,put,pack,load,sha,hasharray,savecsv,write,rows,np,digest
from mesh18 import placement
from native18 import stamp
OUT=HERE/'results'
TMP=HERE/'local'
JOB=Path(os.environ.get('MAG019_CACHE',str(Path(os.environ.get('LOCALAPPDATA',TMP))/'MAG019-comsol'/'pilot1')))
MET=OUT/'metrics';TRACE=OUT/'traces';INDEX=OUT/'native';PLAN=OUT/'plans'
for d in (TMP,JOB,MET,TRACE,INDEX,PLAN,OUT/'fixed'):d.mkdir(parents=True,exist_ok=True)
SEED=HERE.parent/'MAG-017A'/'preserved'/'inputs'
def import_mapper():
    # These designs use the flat pad in MAG-017B. The window subtracted for
    # the 019 family would incorrectly remove 72 mm^3 from B05.
    import importlib,shutil
    home=TMP/'mapper';home.mkdir(exist_ok=True)
    for k in ('config.json','common.py','geometry.py','mapping.py','solid.py'):
        src=HERE.parent/'MAG-017B'/k
        if not (home/k).exists():shutil.copyfile(src,home/k)
        assert sha(src)==sha(home/k)
    orig={k:sys.modules.pop(k,None) for k in ('common','solid','geometry','mapping')}
    sys.path.insert(0,str(home))
    try:
        m=importlib.import_module('mapping')
        assert m.ROOT==home
        return m
    finally:
        sys.path.pop(0)
        for k,v in orig.items():
            sys.modules.pop(k,None)
            if v:sys.modules[k]=v
mp=import_mapper()
@functools.lru_cache(None)
def seed(root):
    assert root in ('B05','B03','N17004','N17007')
    rec=read(SEED/(root+'.json'));p=rec['pose'];a=load(SEED/(root+'.npz'))['a']
    assert rec['hashes']==[hasharray(x) for x in a] and not any(p['tilt_deg'])
    geo=mp.inspect(p,a);assert geo['ok'],geo
    np.testing.assert_allclose(geo['cores'],rec['geometry']['cores'],rtol=0,atol=.001)
    return p,a
for module in (mesh,batch,obs):
    module.OUT=OUT;module.historic=seed
    module.JOB=JOB;module.MET=MET;module.INDEX=INDEX;module.TRACE=TRACE

import threading
lock=threading.RLock()
def mapped(root,level,p,a):
    with lock:
        job=TMP/'mapper'/root/level
        for d in (job/'imports',job/'lattice'):d.mkdir(exist_ok=True,parents=True)
        mp.OUT=mp.LOC=job
        mp.NGRID=(mesh.H if level=='H' else mesh.L).copy()
        mp.h=(mp.HI-mp.LO)/mp.NGRID
        mp.B=mp.N[:,:,None]/mp.wt*(2*mp.gc[None]-1)/mp.h
        np.testing.assert_array_equal(mp.offset,obs.OFS)
        np.testing.assert_array_equal(mp.LO,sh.LO)
        g0=read(SEED/(root+'.json'))['geometry']
        put(job/'seeds.json',{root[0]:dict(geometry=g0)})
        geo=mp.inspect(p,a);assert geo['ok'],geo
        key=digest([p,[hasharray(b) for b in a]])
        name=root+key[:14]
        mp.restore=lambda _: (p,a,dict(geometry=geo,key=key))
        fixed=mp.lattice(name)
        if not fixed.is_file():assert hasharray(a)==hasharray(seed(root)[1])
        r=mp.build(name,freeze=not fixed.is_file())
        g=load(job/(name+'_mesh.npz'))
        g.update(theta=np.deg2rad(p['angles']),size=mp.NGRID,step=mp.h)
        for k,u in zip(('battery','pcb'),mesh.markers(p)):
            g[k]=u
            np.testing.assert_allclose(mesh.grid(g,u)@g['x'],u+mesh.OFS,atol=1e-9)
        if level=='H' and hasharray(a)==hasharray(seed(root)[1]):
            prior=next(x for x in rows(HERE.parent/'MAG-017E-two-chains/study/configuration/seeds.csv') if x['run_id']==root+'_common')
            assert prior['table']==hasharray(g['tb'])
        return g,dict(level=level,root=root,pose=p,grid=mp.NGRID,cells=len(g['e']),vertices=len(g['x']),
                tb=hasharray(g['tb']),mass_mg=g['mass'].sum(),cm=r['cm'],volume=r['phases'],gap=geo['min_gap'],
                inertia_error=r['relative_inertia'],lost=r['omitted_mm3'],lattice=sha(fixed))
batch.meshdata=mapped

def design(q):
    p,a=seed(q['root'])
    pose=copy.deepcopy(p)
    if 'angles' in q:pose['angles']=q['angles']
    if 'shape' in q:
        from shape19 import make
        a,geo=make(q['root'],q['shape'])
    return pose,a
def extended(n,root,p,a,r):
    # Two full preload periods plus four driven periods. Only the output horizon changes.
    w=JOB/n;w.mkdir(exist_ok=True)
    spec=dict(name=n,root=root,pose=p,hashes=[hasharray(f) for f in a],rig=r,cores=4,
              solver='hnlin',level='L',step_ms=1,readout_ms=1,driven=4,end_ms=6*r['T'])
    src=INDEX/(n+'.json')
    if src.exists():
        saved=read(src)
        assert digest(spec)==digest(saved['spec'])
        if (w/'input.npz').exists() and (w/'Robot17.java').exists():
            assert sha(w/'input.npz')==saved['mesh_sha'] and sha(w/'Robot17.java')==saved['java_sha']
            return saved
    g,meta=mapped(root,'L',p,a)
    java=mesh.assemble(g,r,spec['end_ms'])
    f=w/'Robot17.java';f.write_bytes(java)
    pack(w/'input.npz',**g)
    result=dict(spec=spec,meta=meta,mesh_sha=sha(w/'input.npz'),java_sha=sha(f))
    if src.exists():assert result['java_sha']==saved['java_sha'] and meta['tb']==saved['meta']['tb']
    put(src,result)
    return result
def bind(q):
    n=q['name'];p,a=design(q);r=placement(q['h'],q['x'],0,q['T'],'P')
    lev=q['level']
    f=PLAN/(n+'.json')
    if f.exists():assert read(f)==q
    if q.get('cycles')==4:
        assert lev=='L'
        record=extended(n,q['root'],p,a,r)
    else:record=batch.bind(lev,n,q['root'],p,a,r,8 if lev=='H' else 4)
    if 'shape' in q:pack(JOB/n/'surface.npz',points=sh.edge(a[0]))
    put(f,q)
    return record

def case(n,root,h,x,T,role='screen',level='L',**kw):
    return dict(name=n,root=root,h=h,x=x,T=T,role=role,level=level,**kw)
FIRST=[case('P01','B05',68,50,120),case('P02','B03',68,50,120)]

def run(q):
    n=q['name'];m=MET/(n+'.json')
    if m.exists():
        assert read(PLAN/(n+'.json'))==q
        return read(m)
    record=bind(q)
    print(stamp(),'ready',n,record['meta']['grid'],record['meta']['cm'],flush=True)
    batch.issue(n)
    return obs.audit(n)

def pair(qs):
    import concurrent.futures as cf
    assert sum(8 if q['level']=='H' else 4 for q in qs)<=8
    with cf.ThreadPoolExecutor(max_workers=2) as pool:
        fs=[pool.submit(run,q) for q in qs]
        for f,q in zip(fs,qs):
            try:f.result()
            except Exception as e:
                import traceback
                print('case failure',q['name'],repr(e),flush=True);traceback.print_exc()
if __name__=='__main__':
    if sys.argv[1]=='start':pair(FIRST)
    else:
        for q in FIRST:
            r=bind(q);print(q,r['meta']['cm'],r['meta']['gap'])
