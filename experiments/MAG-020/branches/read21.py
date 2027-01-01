"""Read physical observations and short-window board jitter only from COMSOL states."""
from body21 import *
import measure20 as m
from motion19 import motion,readout
import csv
REF=('LC','HC')
origin_record=m.record
def artifact(n):return OLD if n in REF else B
def get(n):return read(artifact(n)/'metrics'/f'{n}.json')
def spec(n):return read(artifact(n)/'native'/f'{n}.json')
def coords(n):return ZERO.copy() if n in REF else np.array(read(PLAN/f'{n}.json')['shape'])
def record(n):
    if n in REF:return origin_record(n)
    r=get(n);q=spec(n);s=q['spec']
    f=TRACE/f'{n}.csv'
    assert r['solved'] and r['timing']['rc']==0 and r['trace_sha']==sha(f)
    assert r['rig']==s['rig']==RIG and s['pose']==POSE and s['root']=='K1'
    assert [hasharray(k) for k in shape(coords(n))[0]]==s['hashes']
    assert q['meta']['lattice']==read(B/f"grid_{s['level']}.json")['lattice']
    raw=np.genfromtxt(f,names=True,delimiter=',')
    np.testing.assert_array_equal(raw['ms'],np.arange(1+s['end_ms']))
    return raw[240:],120,r,q
m.record=record;m.NATIVE=B/'support';m.JOB=JOB
# This adapter reads only LC/HC or cases from the branch run. The legacy
# MAG-019 reference names (including its own G1p) do not apply here.
m.REF=()
m.NATIVE.mkdir(exist_ok=True)
def raw(n):
    if n not in REF:return m.support(n)
    a=OLD/'support'/f'{n}.csv';meta=read(a.with_suffix('.json'))
    t,T,r,_=record(n)
    assert meta['trace']==r['trace_sha'] and meta['table']==sha(a)
    b=np.genfromtxt(a,delimiter=',',names=True)
    np.testing.assert_allclose(t['N_by_W'],b['rear_W']+b['front_W'],atol=1.e-8)
    return t,T,r,b
def board(b):
    z=np.c_[b['nx'],b['ny'],b['nz']]
    z/=np.linalg.norm(z,axis=1)[:,None]
    tilt=np.degrees(np.arccos(z[:,2].clip(-1,1)))
    # Diameter of the normal trajectory over each closed 6 ms window.
    c=np.stack([z[i:i+len(z)-6] for i in range(7)],axis=1)
    ang=np.degrees(np.arccos((c@c.transpose(0,2,1)).min((1,2)).clip(-1,1)))
    return dict(jitter=np.percentile(ang,90),jitter_mean=np.mean(ang),tilt=np.sqrt(np.mean(tilt**2)),
                zspan=np.ptp(b['pcb_Z']),max_tilt=np.max(tilt))
@functools.lru_cache(None)
def summary(n):
    t,T,r,b=raw(n);k=(len(t)-1)//T
    assert k in (4,6) and len(b)==len(t)
    out={}
    for tag,l,h in [('full',0,k),('late',2,k),('common',2,4)]+[(f'c{i+1}',i,i+1) for i in range(k)]:
        i=slice(l*T,h*T+1)
        a=t[i];u=b[i]
        v=motion(a,T);angles=board(u)
        inp=u[['dt_ms','pcb_X','pcb_Y','pcb_Z','nx','ny','nz']].copy()
        inp.dtype.names=('dt','x','y','z','nx','ny','nz')
        win=readout(inp,v['X'])
        support=a['N_by_W'][1:]
        out[tag]=dict(**v,**angles,**win,pct05=100*np.mean(support>=.05),pct20=100*np.mean(support>=.2),
          lost_ms=np.sum(support<1e-8),zero_run=m.runlen(support<1e-8),
          swing_z=np.ptp(a['Y']),drawdown=np.max(np.maximum.accumulate(a['X'])-a['X']))
    np.testing.assert_allclose([[out[f'c{i+1}'][s] for s in ['X','Y','forward','left']] for i in range(k)],
                               np.array(r['full']['cycles'])*[1,-1,1,-1],atol=1e-7)
    return out
def solved(n):
    return (artifact(n)/'metrics'/f'{n}.json').is_file() and get(n)['solved']
def physical(n):
    if not solved(n):return False
    f=summary(n)['full']
    return not get(n)['fail'] and f['pct05']>=90 and f['heading']<=15
KEYS=['F','L','X','Y','jitter','tilt','yaw','roll','force']
FLOOR=np.array([.05,.02,.05,.02,.02,.02,.12,.12,.10])
def response(n):
    s=summary(n);a=s['late'];f=s['full']
    return np.array([a['forward'],a['left'],a['world_x'],a['world_y'],a['jitter'],a['tilt'],
                     f['yaw'],f['roll'],f['peak']])
def qualifies(n):
    if not physical(n):return False
    f=summary(n)['full']
    return f['min_signed']>0 and f['min_net']>=1 and f['Ex']>=.25
def checkpoint(n):
    if solved(n):
        stampfile=B/'summary'/f'{n}.json'
        now=summary(n)
        put(stampfile,now)
        return now
    return None
if __name__=='__main__':
    for n in list(REF)+[p.stem for p in sorted(MET.glob('*.json'))]:
        if solved(n):
            checkpoint(n);print(n,'physical',physical(n),'response',np.round(response(n),5),flush=True)
