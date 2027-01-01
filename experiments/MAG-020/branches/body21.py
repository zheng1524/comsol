"""K1. Five joint shape modes, fixed material volumes, fixed electronics and magnetization."""
from pathlib import Path
import os,sys,functools,threading
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent))
from seed20 import seed,np,mp,e,load,read,put,pack,sha,hasharray,TMP as TMP0,OUT as OLD
from screen20 import magnetic_source,JOB as CACHE
from base18 import sh,savecsv,digest,write
from engine19 import obs,mesh,batch,stamp
from scipy.special import expit
from scipy.optimize import brentq
B=HERE/'results';TMP=TMP0/'branches';JOB=CACHE.parent/'branches'
INDEX=B/'native';MET=B/'metrics';PLAN=B/'plans';TRACE=B/'traces';DATA=B/'choices'
for p in (TMP,JOB,INDEX,MET,PLAN,TRACE,DATA,B/'design'):p.mkdir(exist_ok=True,parents=True)
for m in (batch,obs):
    m.OUT=B;m.JOB=JOB;m.MET=MET;m.INDEX=INDEX;m.TRACE=TRACE
LOCK=threading.RLock()
POSE,ORIG=seed('K1')
RIG=read(OLD/'native/LC.json')['spec']['rig']
assert RIG==dict(e.placement(79,50,0,120,'P'),rotation='CCW +Z view')
D=5
ZERO=np.zeros(D)
LABELS=['pad_differential','pad_span','bridge','lateral','diagonal']
@functools.lru_cache(None)
def bases():
    x,z,y=mp.X[:,None,None],mp.Y[None,:,None],-mp.Z[None,None,:]
    bottom=expit((4.2-z)/.55)*np.clip((abs(x-40)-10)/4,0.,1.)
    r=np.exp(-((x-18)/9)**2);f=np.exp(-((x-81)/10)**2)
    outer=r+f;diff=f-r
    side=np.tanh(y/4.5)
    crown=expit((z-10.2)/.6)
    cap=crown*np.exp(-((x-50)/30)**2)
    # Horizontal and vertical components vary together in each basis direction.
    # First three preserve mirror symmetry. Last two allow left/right asymmetry.
    shapes=[.156*bottom*diff,.165*bottom*outer,
        .145*(np.exp(-((x-55)/9)**2)*crown-np.exp(-((x-29)/6.5)**2)*crown),
        .17*bottom*outer*side,.17*bottom*diff*side]
    return shapes,cap
@functools.lru_cache(maxsize=12)
def _shape(coeff):
    q=np.array(coeff,float)
    assert q.shape==(D,) and np.isfinite(q).all() and np.linalg.norm(q)<4.1
    if (q==0).all():return ORIG,mp.inspect(POSE,ORIG)
    fld=ORIG.copy();shapes,cap=bases()
    for a,v in zip(q,shapes):fld[0]+=a*v
    c=brentq(lambda z:mp.volume(fld[0]+z*cap)-mp.TARGETS[0],-1.1,1.1,xtol=1.e-10)
    fld[0]+=c*cap
    for k,s in [(1,1.),(2,-1.)]:
        dx=.092*q[1]*s+.067*q[2]
        dz=.075*q[0]*s-.050*q[2]
        dy=.11*(q[3]+s*q[4])
        if abs(dx)+abs(dz)+abs(dy)<1.e-12:continue
        fld[k]=mp.interp(ORIG[k],mp.XYZ-[dx,dz,-dy]).reshape(mp.SH)
        fld[k]=mp.level([fld[k]],1400.)[0][0]
    info=mp.inspect(POSE,fld)
    if not info['ok']:raise ValueError(info.get('reason','geometry'))
    assert max(abs(info['gel']-10400.),max(abs(np.array(info['cores'])-1400.)))<1e-4
    return fld,info
def shape(q):return _shape(tuple(q))
def direction_distance(old,new):
    info=sh.movement(old,new)
    rms=np.array([d['rms']*1000 for d in info])
    return dict(by_surface_um=rms,rms_um=np.sqrt(np.mean(rms**2)),peak_um=max(d['peak'] for d in info)*1000)
def trial(q,origin=ZERO,check=True):
    a,g=shape(q)
    total=direction_distance(ORIG,a)
    if total['rms_um']>160. or total['peak_um']>740.:raise ValueError('global surface limit')
    if check:
        for lv in ('L','H'):lattice(a,lv)
    distance=total if not np.any(origin) else direction_distance(shape(origin)[0],a)
    return dict(total=total,step=distance,gap=g['min_gap'],hashes=[hasharray(f) for f in a])
@functools.lru_cache(None)
def limits(lv):
    grid=mesh.L if lv=='L' else mesh.H
    h=(mp.HI-mp.LO)/grid
    nodes=mp.grid([np.linspace(s,t,k+1) for s,t,k in zip(mp.LO,mp.HI,grid)])
    idx=mp.grid([np.arange(k) for k in grid])
    pts=nodes[np.ravel_multi_index(idx.T,grid+1),None]+mp.grid([(np.arange(k)+.5)/k for k in mp.S['quadrature']])[None]*h
    keep=expit(mp.rate*mp.interp(ORIG[0],pts.reshape(-1,3))).reshape(pts.shape[:2]).mean(1)>4e-7
    return h,pts,keep
def lattice(a,lv):
    h,p,keep=limits(lv)
    occ=expit(mp.rate*mp.interp(a[0],p.reshape(-1,3))).reshape(p.shape[:2]).mean(1)
    if not (occ[keep].min()>1.e-9 and occ[~keep].sum()*h.prod()<.01 and occ[~keep].max()<4.e-6):
        raise ValueError('fixed lattice '+lv)
def mapped(q,lv):
    a,geo=shape(q);base=not np.any(q)
    job=TMP/'fixed'/lv
    for d in (job/'imports',job/'lattice'):d.mkdir(exist_ok=True,parents=True)
    mp.OUT=mp.LOC=job;mp.NGRID=(mesh.H if lv=='H' else mesh.L).copy()
    mp.h=(mp.HI-mp.LO)/mp.NGRID
    mp.B=mp.N[:,:,None]/mp.wt*(2*mp.gc[None]-1)/mp.h
    put(job/'seeds.json',{'K':dict(geometry=read(OLD/'design/K1.json')['geometry'])})
    key=digest([POSE,[hasharray(b) for b in a]])
    mp.restore=lambda n:(POSE,a,dict(geometry=geo,key=key))
    if not mp.lattice('K').exists() and not base:raise ValueError('map baseline before trials')
    label='K1' if base else 'K'+key[:16]
    r=mp.build(label,freeze=base)
    g=load(job/(label+'_mesh.npz'))
    g.update(theta=np.deg2rad(POSE['angles']),size=mp.NGRID,step=mp.h)
    for k,u in zip(('battery','pcb'),mesh.markers(POSE)):
        g[k]=u
        np.testing.assert_allclose(mesh.grid(g,u)@g['x'],u+mesh.OFS,atol=1e-9)
    tb=hasharray(g['tb'])
    if base:assert tb==read(OLD/f'grid_K1_{lv}.json')['tb']
    return g,dict(grid=mp.NGRID,tb=tb,mass_mg=g['mass'].sum(),volume=r['phases'],cells=len(g['e']),
        vertices=len(g['x']),gap=geo['min_gap'],cm=r['cm'],omitted=r['omitted_mm3'],
        inertia_error=r['relative_inertia'],lattice=sha(mp.lattice('K1')))
def base_check():
    for lv,n in [('L','LC'),('H','HC')]:
        g,meta=mapped(ZERO,lv)
        orig=read(OLD/'native'/f'{n}.json')
        p=orig['spec']
        assert p['rig']==RIG and p['pose']==POSE and p['hashes']==list(map(hasharray,ORIG))
        java=magnetic_source(g,RIG,p['end_ms'])
        import hashlib
        assert hashlib.sha256(java).hexdigest()==orig['java_sha']
        put(B/f'grid_{lv}.json',dict(**meta,reference=n,java=orig['java_sha']))
def plan(n,q,role,lv='L'):
    assert n.isalnum() and lv in ('L','H')
    return dict(name=n,shape=np.round(q,11).tolist(),role=role,level=lv,root='K1')
def prepare(item):
    n=item['name'];lv=item['level'];q=np.array(item['shape'])
    w=JOB/n;w.mkdir(exist_ok=True)
    p=INDEX/(n+'.json');ticket=PLAN/(n+'.json')
    if ticket.exists():assert read(ticket)==item
    if p.exists() and (w/'input.npz').exists() and (w/'surface.npz').exists():
        old=read(p);assert sha(w/'Robot17.java')==old['java_sha'] and sha(w/'input.npz')==old['mesh_sha']
        return old
    a,_=shape(q)
    info=trial(q)
    g,meta=mapped(q,lv)
    cycles=4 if lv=='L' else 6
    spec=dict(name=n,root='K1',pose=POSE,rig=RIG,hashes=info['hashes'],level=lv,
              driven=cycles,cores=4 if lv=='L' else 8,step_ms=1,readout_ms=1,
              solver='hnlin',end_ms=(cycles+2)*120)
    (w/'Robot17.java').write_bytes(magnetic_source(g,RIG,spec['end_ms']))
    pack(w/'input.npz',**g);pack(w/'surface.npz',points=sh.edge(a[0]))
    entry=dict(spec=spec,meta=meta,mesh_sha=sha(w/'input.npz'),java_sha=sha(w/'Robot17.java'),geometry=info)
    if p.exists():assert read(p)['java_sha']==entry['java_sha']
    put(ticket,item);put(p,entry)
    return entry
def execute(item):
    n=item['name'];f=MET/(n+'.json')
    if f.exists():
        assert read(PLAN/(n+'.json'))==item
        return read(f)
    with LOCK:prepare(item)
    batch.issue(n)
    return obs.audit(n)
def preflight():
    base_check()
    bench=[]
    for j,d in enumerate(np.eye(D)):
        for sign in [1.,-1.]:
            for scale in [1.,.7,.5,.35,.2]:
                try:r=trial(scale*sign*d)
                except (ValueError,AssertionError) as err:print('shrink',j,sign,scale,repr(err),flush=True);continue
                print('basis',j,scale*sign,np.round(r['step']['by_surface_um'],2),round(r['step']['rms_um'],2),r['gap'],flush=True)
                bench.append(dict(i=j,coefficient=scale*sign,**r));break
    assert len(bench)==2*D
    put(B/'preflight.json',bench)
if __name__=='__main__':preflight()
