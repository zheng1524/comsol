"""Static input regression, algebraic checks and immutable output identities. No solve."""
from motion19 import *
import tempfile
def static():
    data=[]
    for n in ('B05','B03'):
        p,a=seed(n)
        for level in ('L','H'):
            g,r=mapped(n,level,p,a)
            assert r['inertia_error']<.05 and abs(r['mass_mg']-17682.8)<.005
            data.append(dict(root=n,level=level,**{k:r[k] for k in ('tb','volume','gap','cm','mass_mg','inertia_error','cells')}))
        x=[.36,-.36,.36,-.36]
        p,a=design(dict(root=n,shape=x))
        for l in 'LH':
            g,r=mapped(n,l,p,a)
            assert r['gap']>=1.045
            java=mesh.assemble(g,placement(68,50,0,120),720 if l=='L' else 960)
            assert len(java)>10000
            print('joint test',n,l,r['tb'],len(java))
    put(OUT/'map_checks.json',data)
def validate():
    import report19
    for expect,u,v in [(0,[2,0],[1,0]),(90,[2,0],[0,1]),(180,[1,0],[-1,0]),(None,[0,0],[1,1])]:
        assert report19.separated(u,v,(0,1))==expect
    assert abs(union_length(np.array([1.,1.,1.3]),3)-1.3)<1.e-10
    assert not union_length([1,1],-2)
    t=np.zeros(21,dtype=[(k,'f8') for k in ('X','Z','yaw','bx','bz','N_by_W','roll','pitch')])
    t['X']=np.arange(21)*.1;t['bx']=t['X']
    assert motion(t,10)['Ex']==1.
    t['X'][11:]=t['X'][9::-1]
    assert motion(t,10)['straight']==0 and motion(t,10)['Ex']==0
    assert len(read(OUT/'geometry_preflight.json'))==16
    if (OUT/'first_segments.json').is_file():
        for x in read(OUT/'first_segments.json'):
            n=x['name'];a,s=analyse(n)
            r=a[0]
            np.testing.assert_allclose([x['coverage'],x['fraction'],x['X'],x['drive_pitch']],
                                       [r['coverage'],r['good_fraction'],r['X'],r['pitch']],atol=1.e-8)
            p=board(n)
            for key,w in x['fixed_forward_strips_mm'].items():
                assert abs(readout(p,float(key))['coverage']-w)<1.e-8
    for n in PRIOR:
        r=analyse(n,True)
        old=next(d for d in rows(OUT/'historical.csv') if d['name']==n and d['window']=='full')
        for k in ('Ex','coverage','straight','length','min_net','roll'):
            assert abs(float(old[k])-r[0][0][k])<1.e-8
    for f in sorted(MET.glob('*.json')):
        n=f.stem;r=read(f);s=read(INDEX/f.name);q=read(PLAN/f.name)
        assert q['name']==n==s['spec']['name'] and s['java_sha']==r['timing']['java_sha']
        assert s['spec']['rig']==placement(q['h'],q['x'],0,q['T']) and s['spec']['level']==q['level']
        assert abs(s['meta']['mass_mg']-17682.8)<.01
        if r['solved']:
            t,T,_=trajectory(n);assert len(t)==s['spec']['driven']*T+1
            z=np.c_[t['X'],t['Z'],t['bx'],t['bz']]
            np.testing.assert_allclose(np.diff(z[::T],axis=0),r['full']['cycles'],atol=1e-8)
            np.testing.assert_allclose(np.linalg.norm(np.diff(z[:,:2],axis=0),axis=1),
                                       np.linalg.norm(np.diff(z[:,2:],axis=0),axis=1),atol=1e-8)
            if (PROBE/f.name).exists():board(n)
    print('checked historical replay, preflight, motion and',len(list(MET.glob('*.json'))),'native records')
if __name__=='__main__':
    if 'static' in sys.argv:static()
    validate()
