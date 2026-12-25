"""Only this module reads archived signed ascent plans."""
from coordinates import *
def signed(tag,o):
    if tag!=SRC:
        seal=read(C/'sealed.json')
        for t in (A,TGT):
            assert seal[t]==filehash(C/(t+'.npz'))
            assert read(C/(t+'.json'))['signature']==Space(observations(t)).signature()
    child={SRC:A,A:A+'_next',TGT:TGT+'_local'}[tag]
    p=read(OLD/'study/plans'/(child+'.json'))
    assert p['base']==tag and p['source']==digest_fields(o['material']) and not p['kkt']['active'] and p['variant'] in ('A','next','local')
    b=Space(o,False);assert b.keys==p['space']['keys']
    assert np.array_equal(b.mask,p['space']['selection']['chosen'])
    d=load(OLD/'study/plans'/(child+'.npz'))
    y={k:d[k]*w for k,w in b.W.items()}
    v=b.vec(y)
    np.testing.assert_allclose(b.N@v,0,atol=1e-10)
    np.testing.assert_allclose(np.linalg.norm(v)*p['space']['norm'][0],p['control_linear'][0],rtol=1.e-10)
    body=Space(o)
    g=body.vec(y)*p['space']['norm'][0]/np.linalg.norm(v)
    np.testing.assert_allclose(body.P(g),g,atol=1e-10)
    return g
