"""Observe possible headroom in the existing MAG-019 inspection proxy. No optimizer or solver."""
from measure20 import REF, OUT, MET, TRACE, JOB, INDEX, read, support, record, np, savecsv, sha, put
from motion19 import readout, TESTS
def inspection(n):
    t,T,m,u=support(n)
    b=u[['dt_ms','pcb_X','pcb_Y','pcb_Z','nx','ny','nz']].copy()
    b.dtype.names=('dt','x','y','z','nx','ny','nz')
    s=t['X'][-1]-t['X'][0]
    out=[]
    for v in TESTS:
        r=readout(b,s,*v)
        k=v[0]
        dirs=np.c_[u['nx'],u['ny'],u['nz']]
        angle=np.degrees(np.arccos(np.sum(dirs[:-k]*dirs[k:],axis=1).clip(-1,1)))
        assert 0<=r['coverage']<=max(0.,s)+1.e-10
        out.append(dict(case=n,X=s,window_ms=len(t)-1,**r,p90_normal_change=np.percentile(angle,90),
            percent=100*r['coverage']/s if s>0 else ''))
    return out
def source():
    case=['L79','LC']
    p,q=[read(INDEX/f'{n}.json') for n in case]
    assert p['mesh_sha']==q['mesh_sha']
    T=p['spec']['rig']['T']
    assert q['spec']==dict(p['spec'],name='LC',rig=dict(p['spec']['rig'],rotation='CCW +Z view'))
    a,b=[np.genfromtxt(TRACE/(n+'.csv'),names=True,delimiter=',')[:2*T+1] for n in case]
    for k in 'XYZ':np.testing.assert_allclose(a[k],b[k],atol=1.e-6,rtol=0)
    f=OUT/'turn_check.json'
    if not f.exists():
        x,y=[JOB/n/'Robot17.java' for n in case]
        assert sha(x)==p['java_sha'] and sha(y)==q['java_sha']
        before=b'v("ms180","-cos(ph18)");'
        after=b'v("ms180","cos(ph18)");'
        assert x.read_bytes().count(before)==1 and x.read_bytes().replace(before,after)==y.read_bytes()
        put(f,dict(same_mesh=p['mesh_sha'],original=sha(x),reversed=sha(y),before=before.decode(),after=after.decode(),
            raw_initial_match_ms=2*T))
    d=read(f)
    assert d['same_mesh']==q['mesh_sha'] and p['java_sha']==d['original'] and q['java_sha']==d['reversed']
def main():
    source()
    rows=[]
    for n in list(REF)+[p.stem for p in sorted(MET.glob('*.json')) if read(p)['solved']]:
        r=inspection(n);rows.extend(r)
        if n in ('LC','LR','HC','H0','HR'):
            print(n,[(k,round(float(r[0][k]),3)) for k in ('good_fraction','coverage','percent','p90_normal_change')])
    savecsv(OUT/'board_windows.csv',rows)
if __name__=='__main__':main()
