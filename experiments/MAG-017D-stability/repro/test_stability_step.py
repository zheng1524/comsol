"""Purely synthetic small trust-region problems. No COMSOL calls or measured values."""
import json
import numpy as np
from unittest.mock import patch
from stability_step import linear_check, propose, TOL

def test():
    q = propose([.010,.006,.002,.016,.002], [], [], 1.)
    np.testing.assert_allclose(q['step'],[.5,.3,.1,.8,.1],atol=1e-7)
    assert q['mode']=='advance' and abs(q['predicted_gain']-.020)<TOL
    # Active guard forbids gain along x. Improve via y.
    q=propose([1.,2.], [[1.,0.]], [0.], .5)
    np.testing.assert_allclose(q['step'],[0.,.5],atol=1.e-6)
    # A repair may have to sacrifice advance. Existing violation and new guard.
    g=[1.,1.];H=[[1.,0.],[0.,1.]];c=[.4,-.1]
    q=propose(g,H,c,1.)
    np.testing.assert_allclose(q['step'],[-.4,.1],atol=1.e-6)
    assert q['mode']=='restore' and q['predicted_gain']<0 and q['predicted_drop']>.399
    # A shape projection loses a guard, exceeds trust radius or makes no progress.
    for s in ([-.4,.2],[-1.1,0.],[0.,0.]):
        assert not linear_check(g,H,c,1.,s)['linear_ok']
    assert not linear_check([1.,1.],H,[.4,.1],1.,[-.2,.01])['linear_ok']
    # Full repair impossible in this radius. Never worsen the second violation.
    q=propose([0.,1.],H,[1.,.1],.5)
    assert q['status']=='proposal' and abs(q['predicted_drop']-.5)<1.e-6
    assert q['predicted_c'][1]<=.1+TOL
    # Both equally violated, isotropic cost and no advance gradient.
    q=propose([0.,0.],H,[1.,1.],1.)
    np.testing.assert_allclose(q['step'],[-2**-.5]*2,atol=1.e-6)
    for args in [([1.],[[1.],[-1.]],[1.,1.],1.),([1.],[[1.],[-1.]],[1.,0.],1.),
                 ([0.],[],[],1.),([1.],[[0.]],[1.],1.),([1.],[[1.]],[0.],1.)]:
        r=propose(*args)
        assert r['step'] is None and r['status']!='proposal'
    for args in [([1],[[np.nan]],[0],1),([1],[[1,0]],[1],1),([1],[],[],0),
                 ([1],[],[],2.1),([1],[],[1],1)]:
        try:propose(*args)
        except ValueError:continue
        raise AssertionError('invalid input accepted')
    with patch('stability_step._solve',return_value=None):
        assert propose([1.],[],[],1.)['step'] is None
        assert propose([1.],[[1.]],[1.],1.)['step'] is None
    # Coordinate rotations must leave physical predictions unchanged.
    U=np.array([[.6,-.8],[.8,.6]])
    q=propose(np.array(g)@U,np.array(H)@U,c,1.)
    np.testing.assert_allclose(U@q['step'],[-.4,.1],atol=1.e-6)
    json.dumps(q,allow_nan=False)
    print('PASS: advance, multi-constraint restoration, guards, conflict, projection, missing evidence, solver failure, coordinate invariance. Synthetic only.')
if __name__=='__main__':test()
