"""Synthetic checks only, no historical or simulated robot scores."""
import numpy as np
from tilt_pullback import tilt
from chain_metrics import effects,repair_progress

def run():
    if not __debug__:raise ValueError('do not disable tests with -O')
    rng=np.random.default_rng(17)
    for planar in (False, True):
        p=rng.normal(size=(22,3))
        if planar:p[:,1]=0
        theta=np.zeros(1201)
        theta[88:93]=np.deg2rad(-20)
        theta[300]=np.deg2rad(15.)
        theta[1200]=np.deg2rad(20.)
        c,s=np.cos(theta),np.sin(theta)
        r=np.tile(np.eye(3),(1201,1,1))
        r[:,1,1]=r[:,2,2]=c
        r[:,1,2]=-s;r[:,2,1]=s
        a=p@r.transpose(0,2,1)+rng.normal(size=(1201,1,3))
        out=tilt(p,a)
        np.testing.assert_allclose(out['roll_deg'],np.degrees(theta),atol=1e-9)
        assert out['intervals_ms']==[(88,92),(300,300),(1200,1200)] and out['upright']
        assert out['soft_excess']>=out['raw_excess']
        a+=rng.normal(size=a.shape)*.004
        grad=tilt(p,a)['d_soft_d_positions_per_mm']
        np.testing.assert_allclose(grad.sum(1),0,atol=1e-12)
        for _ in range(4):
            d=rng.normal(size=a.shape)
            h=1.e-6
            z=lambda b:tilt(p,b,derivative=False)['soft_excess']
            fd=(z(a+h*d)-z(a-h*d))/(2*h)
            np.testing.assert_allclose(fd,np.sum(grad*d),atol=2e-7,rtol=1e-6)
    res=repair_progress(['tilt'],['tilt'],{'tilt':20./12-1},{'tilt':15./12-1})
    assert res['progress'] and res['unresolved']==['tilt']
    assert repair_progress(['tilt'],[],{'tilt':.25},{'tilt':0})['progress']
    assert not repair_progress(['tilt'],['peak'],{'tilt':.25},{'tilt':0})['progress']
    assert not repair_progress(['tilt','rise'],['tilt','rise'],{'tilt':.6,'rise':.1},{'tilt':.2,'rise':.15})['progress']
    f=effects(5,7,6,10)
    assert f['interaction_mm']==2 and f['total_mm']==5
    assert f['symmetric_shape_mm']==3 and f['symmetric_angle_mm']==2
    for call in (lambda:effects(5,None,6,10),lambda:tilt(p,a[:-1]),
                 lambda:repair_progress(['tilt'],['tilt'],{'tilt':True},{'tilt':.1})):
        try:call()
        except ValueError:continue
        raise AssertionError('invalid input allowed')
    print('PASS synthetic only: PCB roll intervals, marker derivatives, partial repair, new failures, 4-corner contrasts.')
if __name__=='__main__':run()
