"""Postprocess archived COMSOL output. No simulator calls."""
from seed20 import HERE, PREV, OUT, INPUT, seed, e, Path, load, put, read, pack, np, sha, hasharray
from screen20 import INDEX,TRACE,MET,JOB,PLAN
from motion19 import motion, ROT
from base18 import savecsv
import io,sys

NATIVE=OUT/'support'
NATIVE.mkdir(exist_ok=True)
REF=('P04','H0','G1p','HB')
def src(n):
    return PREV/'results' if n in REF else OUT
def record(n):
    p=src(n)
    m=read(p/'metrics'/f'{n}.json')
    meta=read(p/'native'/f'{n}.json')
    spec=meta['spec'];T=m['rig']['T']
    f=p/'traces'/f'{n}.csv'
    assert m['solved'] and m['timing']['rc']==0 and sha(f)==m['trace_sha']
    assert m['rig']==spec['rig']
    raw=np.genfromtxt(f,names=True,delimiter=',')
    np.testing.assert_array_equal(raw['ms'],np.arange(spec['end_ms']+1))
    assert spec['end_ms']==(spec['driven']+2)*T
    t=raw[2*T:]
    assert len(t)==T*spec['driven']+1
    if n not in REF:
        p,a=seed(spec['root'])
        assert p==spec['pose'] and [hasharray(f) for f in a]==spec['hashes']
    return t,T,m,meta
def export_support(n):
    # First moments and rear/fore reactions are integrated over reference X<50 and X>=50 mm.
    t,T,m,meta=record(n)
    cache=(e.JOB if n in REF else JOB)/n
    assert sha(cache/'batch.log')==m['timing']['log_sha']
    assert sha(cache/'input.npz')==meta['mesh_sha']
    assert sha(cache/'Robot17.java')==meta['java_sha']==m['timing']['java_sha']
    # Check against the archived solver lines directly, not a numerical differentiation of the path.
    with (cache/'batch.log').open('rb') as stream:
        parsed=np.stack([np.fromstring(r[9:],sep=' ') for r in stream if r.startswith(b'M17 DATA ')])
    with np.load(cache/'motion.npz') as q:
        np.testing.assert_array_equal(q['trace'],parsed)
        u=q['u'][2*T:].reshape(len(t),3,-1).transpose(0,2,1)*1e-6
        R=q['pcb'][2*T:]
    g=load(cache/'input.npz')
    np.testing.assert_allclose(R,e.obs.fit(g,g['pcb'],u)[0],rtol=0,atol=1e-8)
    np.testing.assert_allclose(R[:,:,1][:,1],t['up'],rtol=0,atol=1e-8)
    # Q1 interpolation at PCB marker points. Absolute world height is old Y.
    N=e.mesh.grid(g,g['pcb'])
    centre=np.stack([(N@v).mean(0) for v in u])+g['pcb'].mean(0)+e.mesh.OFS
    data=parsed[2*T:]
    W=9.81*data[:,1];rear=data[:,8]/W;front=(data[:,7]-data[:,8])/W
    assert min(front.min(),rear.min())>=-1.e-9
    np.testing.assert_allclose(rear+front,t['N_by_W'],atol=1e-8,rtol=0)
    out=np.c_[t['ms']-2*T,rear,front,centre@ROT.T,R[:,:,1]@ROT.T]
    buf=io.StringIO()
    np.savetxt(buf,out,fmt='%.12g',delimiter=',',header='dt_ms,rear_W,front_W,pcb_X,pcb_Y,pcb_Z,nx,ny,nz',comments='')
    f=NATIVE/(n+'.csv');e.write(f,buf.getvalue())
    put(f.with_suffix('.json'),dict(source=n,table=sha(f),log=m['timing']['log_sha'],trace=m['trace_sha']))
def support(n):
    t,T,m,meta=record(n)
    f=NATIVE/(n+'.csv')
    if not f.exists():export_support(n)
    check=read(f.with_suffix('.json'))
    assert check['log']==m['timing']['log_sha'] and check['table']==sha(f) and check['trace']==m['trace_sha']
    u=np.genfromtxt(f,delimiter=',',names=True)
    np.testing.assert_array_equal(u['dt_ms'],np.arange(len(t)))
    np.testing.assert_allclose(u['rear_W']+u['front_W'],t['N_by_W'],atol=1e-8,rtol=0)
    np.testing.assert_allclose(u['nx']**2+u['ny']**2+u['nz']**2,1.,atol=1e-8,rtol=0)
    return t,T,m,u
def runlen(b):
    a=np.diff(np.r_[0,np.array(b,dtype=int),0])
    return int(np.max(np.flatnonzero(a<0)-np.flatnonzero(a>0),initial=0))
def metrics(n):
    t,T,m,u=support(n)
    k=(len(t)-1)//T
    windows=[('full',0,k)]+([('late',2,k)] if k>=4 else [])+[(f'cycle{i+1}',i,i+1) for i in range(k)]
    rows=[]
    for label,i,j in windows:
        win=slice(i*T,j*T+1)
        x=t[win];b=u[win]
        r=motion(x,T)
        # Intervals (start,end] assign each 1 ms sample to a single cycle.
        F=x['N_by_W'][1:];rear=b['rear_W'][1:];front=b['front_W'][1:]
        normal=np.rad2deg(np.arccos(b['nz'].clip(-1,1)))
        nx=np.diff(x['X'][::T]);v=x['X']-x['X'][0]
        rr=dict(case=n,design=m['root'],level=m['level'],h=m['rig']['h'],T=T,window=label,
            **r,step_sd=nx.std(),range_cm_z=np.ptp(x['Y']),range_pcb_z=np.ptp(b['pcb_Z']),
            normal_rms=np.sqrt(np.mean(normal**2)),normal_max=normal.max(),
            on05_pct=100*np.mean(F>=.05),on20_pct=100*np.mean(F>=.2),
            no_support_ms=int((F<1.e-8).sum()),max_zero_ms=runlen(F<1.e-8),max_light_ms=runlen(F<.05),
            near_zero_pct=100*np.mean(F<1.e-8),meanF=F.mean(),floor_min=x['floor'].min(),
            rear_dominant_ms=int(((rear>.7*F)&(F>=.2)).sum()),
            front_dominant_ms=int(((front>.7*F)&(F>=.2)).sum()),
            signed_left=x['bz'][0]-x['bz'][-1],
            backtrack=np.max(np.maximum.accumulate(v)-v),flags=' '.join(m['fail']))
        rows.append(rr)
    np.testing.assert_allclose(np.array([[r['X'],-r['Y'],r['forward'],-r['left']] for r in rows[-k:]]),
                               m['full']['cycles'],atol=1.e-8,rtol=0)
    assert sum(r['no_support_ms'] for r in rows[-k:])==rows[0]['no_support_ms']
    return rows
def collect():
    selected=list(REF)+[p.stem for p in sorted(MET.glob('*.json')) if read(p)['solved']]
    reports=[]
    for n in selected:
        rr=metrics(n);reports+=rr
        r=rr[0]
        print(n, 'steps',np.round([x['X'] for x in rr[-r['steps']:]],3),'on5/20%, lost/longest, peak, cmZ, tiltRMS, yaw, roll',
              np.round([r[k] for k in ('on05_pct','on20_pct','no_support_ms','max_zero_ms','peak','range_cm_z','normal_rms','yaw','roll')],2),r['flags'],flush=True)
    savecsv(OUT/'measures.csv',reports)
    return reports
if __name__=='__main__':collect()
