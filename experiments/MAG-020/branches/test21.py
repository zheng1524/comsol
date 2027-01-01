"""Deterministic algebra tests only. No simulated data enter any study artifact."""
import search21 as s
from unittest.mock import patch
def test():
    np=s.np;d=s.D
    # An affine vector function with linear cross-effects in five independent variables.
    J=np.eye(9,d)
    J[0]=[.6,.3,-.3,0.,0.];J[1]=[0.,0.,0.,.22,.34]
    J[2:4]=J[:2];J[4]=[.11,-.23,.09,0.,0.];J[6]=[0.,0.,0.,1.5,1.9]
    names={'LC':s.ZERO}
    g=s.read(s.DATA/'00_probes.json')
    for w in s.items(g):names[w['name']]=np.array(w['shape'])
    at=s.response('LC')
    def resp(n):return at+J@(names[n]/s.SCALE)
    def fake(n):return dict(spec=dict(level='L',rig=s.RIG))
    def mocktrial(q,p):return dict(step=dict(rms_um=40*np.linalg.norm((q-p)/s.SCALE)))
    with (patch.object(s,'response',resp),patch.object(s,'coords',lambda n:names[n]),
          patch.object(s,'spec',fake),patch.object(s,'physical',lambda name:True),
          patch.object(s,'trial',mocktrial),patch.object(s,'lookup',lambda q:None)):
        f=s.model(g)
        np.testing.assert_allclose(np.array([m['g_projected'] for m in f['models']]),J,atol=5e-8)
        for branch in s.BR:
            p=s.propose('Test'+branch,'LC',branch,g,f)
            assert len(p)==2
            for r in p:
                q=np.array(r['input']['shape'])/s.SCALE
                assert np.abs(q).sum()<=s.R0+1e-7
                z=at+J@q
                for label,y in r['prediction'].items():assert abs(z[s.KEYS.index(label)]-y)<1e-6
            dirs=s.directions(branch,f,dict(accepted=False,selected='LC'))
            np.testing.assert_allclose(np.array(dirs)@np.array(dirs).T,np.eye(2),atol=1e-7)
            print('passed',branch)
def test_cache_namespace():
    # G1p is also a reference from MAG-019. A fresh branch replay must
    # resolve the local record even if that earlier cache is present.
    assert 'G1p' not in s.m.REF
    assert s.m.JOB==s.JOB and s.m.NATIVE==s.B/'support'
    if s.solved('G1p'):
        s.raw('G1p')
        saved=s.read(s.m.NATIVE/'G1p.json')
        assert saved['log']==s.get('G1p')['timing']['log_sha']
        assert saved['log']!=s.read(s.OLD/'support/G1p.json')['log']
        print('passed branch and archive G1p isolation')
if __name__=='__main__':
    test_cache_namespace()
    test()
