"""Run named initial-state checks in isolated directories. There are NO branch updates."""
from seed20 import *
from concurrent.futures import ThreadPoolExecutor
import shutil, threading
from engine19 import mesh, batch, obs, placement, digest, stamp
JOB=Path(os.environ.get('MAG020_CACHE',str(Path(os.environ.get('LOCALAPPDATA',TMP))/'MAG020-comsol'/'start')))
INDEX=OUT/'native';MET=OUT/'metrics';TRACE=OUT/'traces';PLAN=OUT/'plans'
for d in (JOB,INDEX,MET,TRACE,PLAN):d.mkdir(exist_ok=True,parents=True)
for module in (batch,obs):
    module.OUT=OUT;module.historic=seed;module.JOB=JOB;module.MET=MET;module.INDEX=INDEX;module.TRACE=TRACE
lock=threading.RLock()
def map_input(root,level):
    pose,a=seed(root)
    geo=mp.inspect(pose,a);assert geo['ok'],geo
    job=TMP/'mapping'/root/level
    for d in [job/'imports',job/'lattice']:d.mkdir(exist_ok=True,parents=True)
    mp.OUT=mp.LOC=job
    mp.NGRID=(mesh.H if level=='H' else mesh.L).copy()
    mp.h=(mp.HI-mp.LO)/mp.NGRID
    mp.B=mp.N[:,:,None]/mp.wt*(2*mp.gc[None]-1)/mp.h
    np.testing.assert_allclose(mp.offset,obs.OFS)
    np.testing.assert_allclose(mp.LO,e.sh.LO)
    key=digest([pose,[hasharray(b) for b in a]])
    put(job/'seeds.json',{root[0]:dict(geometry=geo)})
    mp.restore=lambda n:(pose,a,dict(geometry=geo,key=key))
    r=mp.build(root,freeze=True)
    g=load(job/(root+'_mesh.npz'))
    g.update(theta=np.deg2rad(pose['angles']),size=mp.NGRID,step=mp.h)
    for k,u in zip(('battery','pcb'),mesh.markers(pose)):
        g[k]=u
        np.testing.assert_allclose(mesh.grid(g,u)@g['x'],u+mesh.OFS,atol=1.e-9)
    assert abs(g['mass'].sum()-17682.8)<.01 and r['relative_inertia']<.05
    if root=='B03':
        ref=read(PREV/'results'/'native'/('H0.json' if level=='H' else 'P04.json'))
        assert hasharray(g['tb'])==ref['meta']['tb']
    return g,dict(root=root,grid=mp.NGRID,volume=r['phases'],mass_mg=g['mass'].sum(),
          cm=r['cm'],inertia_error=r['relative_inertia'],tb=hasharray(g['tb']),cells=len(g['e']),
          vertices=len(g['x']),gap=geo['min_gap'],omitted=r['omitted_mm3'])
def config(n,root,h,T,x=50,level='L',cycles=None,turn='CW'):
    assert root in ('K1','K1R','B03') and level in ('L','H') and turn in ('CW','CCW')
    assert n.isalnum()
    q=dict(name=n,root=root,h=h,T=T,x=x,level=level,cycles=cycles or (6 if level=='H' else 4))
    if turn=='CCW':q['turn']=turn
    return q
def rig_for(q):
    rig=placement(q['h'],q['x'],0,q['T'],'P')
    if q.get('turn')=='CCW':rig['rotation']='CCW +Z view'
    return rig
def magnetic_source(g,rig,end_ms):
    # Legacy orientation labels refer to the original solver axes.
    # With +Z up, CCW here is +Z -> -X -> -Z -> +X, same +Z static preload.
    java=mesh.assemble(g,dict(rig,rotation='CW +Z view'),end_ms)
    if rig['rotation']=='CCW +Z view':
        old=b'v("ms180","-cos(ph18)");'
        new=b'v("ms180","cos(ph18)");'
        assert java.count(old)==1 and java.count(b'v("ms181","sin(ph18)");')==1
        java=java.replace(old,new)
    return java
def prepare(q):
    n=q['name'];root=q['root'];lev=q['level'];w=JOB/n
    w.mkdir(exist_ok=True,parents=True)
    p,a=seed(root);rig=rig_for(q)
    spec=dict(name=n,root=root,pose=p,hashes=[hasharray(f) for f in a],rig=rig,cores=8 if lev=='H' else 4,
              solver='hnlin',level=lev,step_ms=1,readout_ms=1,driven=q['cycles'],end_ms=(2+q['cycles'])*q['T'])
    dest=INDEX/(n+'.json');plan=PLAN/(n+'.json')
    if dest.exists():
        old=read(dest);assert digest(spec)==digest(old['spec']) and read(plan)==q
        if (w/'input.npz').is_file() and (w/'Robot17.java').is_file():
            assert sha(w/'input.npz')==old['mesh_sha'] and sha(w/'Robot17.java')==old['java_sha']
            return old
    g,meta=map_input(root,lev)
    java=magnetic_source(g,rig,spec['end_ms'])
    (w/'Robot17.java').write_bytes(java);pack(w/'input.npz',**g)
    record=dict(spec=spec,meta=meta,mesh_sha=sha(w/'input.npz'),java_sha=sha(w/'Robot17.java'))
    if dest.exists():assert old['java_sha']==record['java_sha'] and old['meta']['tb']==meta['tb']
    put(plan,q);put(dest,record)
    return record
def single(q):
    n=q['name']
    if (MET/(n+'.json')).is_file():
        assert read(PLAN/(n+'.json'))==q
        return read(MET/(n+'.json'))
    with lock:prepare(q)
    print(stamp(),'launch',q,flush=True)
    batch.issue(n)
    return obs.audit(n)
def run(qs):
    assert qs and len({q['name'] for q in qs})==len(qs)
    assert sum(8 if q['level']=='H' else 4 for q in qs)<=8
    assert shutil.disk_usage(JOB).free>850*1024**2
    with ThreadPoolExecutor(max_workers=len(qs)) as pool:
        for res in pool.map(single,qs):print('audit',res['name'],res['solved'],res['fail'],flush=True)
def parse(arg):
    name,root,h,T,x,level,*spin=arg.split(',')
    assert len(spin)<=1
    return config(name,root,int(h),int(T),int(x),level,turn=spin[0] if spin else 'CW')
def grids():
    for design in ('K1','K1R'):
        for level in ('L','H'):
            _,info=map_input(design,level)
            put(OUT/f'grid_{design}_{level}.json',info)
if __name__=='__main__':
    if sys.argv[1:]==['--grids']:grids()
    else:run([parse(x) for x in sys.argv[1:]])
