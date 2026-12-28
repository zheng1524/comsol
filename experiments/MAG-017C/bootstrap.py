"""Prepare B1 exactly once, without accessing the preceding run's local solver state."""
from mapping import *
import shutil,subprocess
BROOT=ROOT.parent/'MAG-017B'
BASE_SHA='fed366451c24ecc12d64df9e680eca1bf9031b54'
B1KEY='fab22e7edba4d1e93e41bf79a659550a905460a40d2a59e03ba42574c0eb9645'

def offline():
    old=BROOT/'study/evidence/B1v.npz'
    arr=load(old)
    t=arr['data']
    x=1000*t[:,2:5]/t[:,1,None]
    np.testing.assert_allclose(x,arr['cm'],atol=1e-11,rtol=0)
    np.testing.assert_allclose(t[:,0],np.arange(321)*.003,atol=1e-10)
    dx=np.diff(x[80::40],axis=0)
    total=x[-1,0]-x[80,0]
    last=(x[-1,0]-x[240,0])/2
    assert abs(dx[:,0].sum()-total)<1e-10
    np.testing.assert_allclose([total,dx[0,0],last],[15.913771,-.663530,3.166253],atol=5e-7,rtol=0)
    q=dict(source_hash=filehash(old),timing=False,S6=total,D6=total/6,Dlast2=last,dx=dx[:,0],dz=dx[:,2],scored=len(x[80:]))
    put(OUT/'offline.json',q)
    log('offline',q)

def prepare():
    assert not (OUT/'budget.json').exists()
    assert subprocess.run(['git','diff','--quiet',BASE_SHA,'--','../MAG-017B','../MAG-017A/preserved']).returncode==0
    subprocess.run([sys.executable,'-B',str(ROOT/'read_seeds.py')],check=True)
    assert read(OUT/'seeds.json')['B']==read(BROOT/'study/seeds.json')['B']
    for f in ['design/B0.json','design/B1.json','patches/B1.npz','lattice/B.npz']:
        path=OUT/f
        path.parent.mkdir(exist_ok=True)
        src=BROOT/'study'/f
        if not path.exists():shutil.copyfile(src,path)
        assert filehash(path)==filehash(src)
    d,a,r=restore('B1')
    assert r['key']==B1KEY and r['parent']=='B0'
    geo=inspect(d,a)
    assert geo['ok'] and geo['lead'] and geo['cover_min_field']>=-1e-6
    np.testing.assert_allclose(geo['cores'],[1620,1180],atol=.001,rtol=0)
    ref=read(BROOT/'study/imports/B1.json')
    imp=build('B1')
    g=mesh('B1')
    for k in ['table','mesh','key','hexes','vertices','stable','angles_deg']:assert imp[k]==ref[k],k
    np.testing.assert_array_equal(g['M'],ref['M_A_m'])
    np.testing.assert_allclose(np.degrees(np.arctan2(*g['M'][:,::-1].T)),d['angles'],atol=1.e-10)
    put(OUT/'static/B1.json',dict(base=BASE_SHA,key=r['key'],hashes=r['hashes'],geometry=geo,table=ref['table'],mesh=ref['mesh'],
        angles_deg=d['angles'],volume=imp['phases'],coordinates=sha(g['x']),connectivity=sha(g['e']),M=sha(g['M'])))
    log('restored',r['key'],geo['min_gap'])
    offline()

if __name__=='__main__':
    prepare()
    from transpose_test import check
    check('B')
