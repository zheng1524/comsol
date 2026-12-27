"""Bind the actual Q1 arrays to each row. No dependency outside this directory."""
from common import *
from measure import Grid,arrays,loads,PER,DT,STEPS,STRIDE,G0
from geometry import rotation,inspect,rigid,VQ
import csv,platform,numba,scipy
BASE='97ebd08e7a7c98ead24f691b2c275689d0bbbca4'
def rows():
    with (ROOT/'plan_all.csv').open(encoding='utf-8-sig',newline='') as f:
        return list(csv.DictReader(f))
def inputs(r):
    name=r['id']
    p=ROOT/'inputs'/name
    a=load(p.with_suffix('.npz'))['a'];rec=read(p.with_suffix('.json'))
    assert rec['id']==name and a.shape==(3,205,41,53) and np.isfinite(a).all()
    assert [sha(x) for x in a]==rec['hashes']
    assert digest([CFG,rec['hashes'],rec['pose']])==rec['key']==r['geometry_key']
    pos=dict(rec['pose'],angles=[float(r['angle1_deg']),float(r['angle2_deg'])])
    assert digest([rec['key'],pos])==r['input_id']
    assert (pos['angles']==rec['pose']['angles'])==(r['native']=='True')
    centers=np.array([np.argwhere(f>0).mean(0)*H+LO for f in a[1:]])
    order=sorted(range(2),key=lambda i:(centers[i,0],centers[i,2],i))
    assert order[0]+1==int(r['low_X_core'])
    src=read(ROOT/'inputs'/(r['angle_source']+'.json'))
    srcrow=next(q for q in rows() if q['id']==r['angle_source'])
    ix=int(srcrow['low_X_core'])-1
    assert np.array_equal(np.array(pos['angles'])[order],np.array(src['pose']['angles'])[[ix,1-ix]])
    return pos,a,rec,centers
def build(r,hard=False):
    pos,a,rec,centers=inputs(r)
    g=rec['geometry']
    if hard:
        check=inspect(pos,a)
        assert check['ok'] and check['lead'] and check['cover_min_field']>=-1.e-6
        np.testing.assert_allclose(check['cores'],g['cores'],atol=1.e-5,rtol=0)
        assert abs(check['min_gap']-g['min_gap'])<1.e-5
    assert g['ok'] and g['min_gap']>=1.045 and pos['Q'][1][1]==5.
    assert len(pos['angles'])==2 and CFG['cover_mm']==1.5
    m=Grid(pos,.52,a,np.array(g['cores']))
    b=arrays(m);vol=m.V.sum(0)
    np.testing.assert_allclose(vol,np.r_[10400,g['cores'],VQ],rtol=0,atol=.001)
    assert abs(m.total-17682.8)<.01 and m.mu==CFG['mu']['ABS']==b[-1] and not EXPLICIT
    assert DT==.024 and STEPS==40000 and STRIDE==125 and PER==5000
    for j in range(2):
        np.testing.assert_allclose(m.local[j]@m.R0[j,3:].T+m.R0[j,0],m.x0,atol=1.e-10)
    assert np.max(abs(m.R0[:,1:3]))==0.
    # Recover M from the exact two force columns sent to elastic(), in core-ID order.
    M,_,rank,_=np.linalg.lstsq(m.V[:,1:3],b[6][:,2:],rcond=None)
    assert rank==2
    np.testing.assert_allclose(m.V[:,1:3]@M,b[6][:,2:],rtol=1.e-10,atol=1.e-9)
    np.testing.assert_allclose(np.linalg.norm(M,axis=1),105.,atol=1.e-8,rtol=0)
    ang=np.rad2deg(np.arctan2(M[:,1],M[:,0]))
    err=max(abs((ang-pos['angles']+180)%360-180))
    assert err<1.e-9
    sig=digest([sha(u) if isinstance(u,np.ndarray) else u for u in (*b,m.x0,m.R0)])
    return m,dict(run_id=r['run_id'],id=r['id'],input_id=r['input_id'],model_id=sig,
        core1_deg=ang[0],core2_deg=ang[1],angle_error_deg=err,low_X_core=r['low_X_core'],
        goal1=g['cores'][0],goal2=g['cores'][1],core1_mm3=vol[1],core2_mm3=vol[2],gel_mm3=vol[0],
        mg=m.total,rigid_mm3=vol[3:],corrections_mm=m.offsets,raw_mm3=m.uncorrected,
        cells=len(m.cells),min_gap_mm=g['min_gap'],battery_pcb_mm=g['clearances_mm'][0],
        X1=centers[0,0],X2=centers[1,0],Z1=centers[0,2],Z2=centers[1,2],Q=pos['Q'],tilt=pos['tilt_deg'])
def versions():
    return dict(parent=BASE,python=platform.python_version(),numpy=np.__version__,numba=numba.__version__,
        scipy=scipy.__version__,code={p.name:filehash(p) for p in sorted(ROOT.glob('*.py'))},
        config=filehash(ROOT/'config.json'),plan=filehash(ROOT/'plan_all.csv'),criteria=filehash(ROOT/'rules.json'))
def preflight():
    from concurrent.futures import ThreadPoolExecutor
    cases=rows()
    assert len(cases)==len({q['input_id'] for q in cases})==29
    assert len({q['id'] for q in cases})==17
    for k in [0,PER//2,2*PER,PER*5//2,3*PER,PER*13//4,STEPS]:
        B,g=loads(k)
        np.testing.assert_allclose(g,G0*min(1.,2*k/PER))
        np.testing.assert_allclose(B,np.sqrt(562.5)*.001*np.array([np.cos(2*np.pi*k/PER),np.sin(2*np.pi*k/PER),0])*np.clip(k/PER-2,0,1),atol=1e-12)
    def one(r):
        _,meta=build(r,r['mode']!='paired')
        log(r['run_id'],meta['mg'],meta['core1_deg'],meta['core2_deg'])
        return meta
    with ThreadPoolExecutor(2) as pool: result=list(pool.map(one,cases))
    assert len({a['model_id'] for a in result})==len(cases)
    table('bindings',result)
    put(OUT/'preflight.json',dict(at=now(),count=len(result),model={r['run_id']:r['model_id'] for r in result},
        max_angle_error_deg=max(a['angle_error_deg'] for a in result),max_volume_error=max(max(abs(a[f'core{i}_mm3']-a[f'goal{i}']) for i in (1,2)) for a in result)))
if __name__=='__main__':preflight()
