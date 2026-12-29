"""Offline, synthetic kinematics only. No COMSOL calls or reference scores."""
import json
import numpy as np
from timing import NFRAMES, START, LATE, SAMPLE_MS, LAST, FRAMES_PER_CYCLE as FPC
from motion_screen import screen, basis


def synthetic(dx=(1,1,1,1,1,1), dz=(0,)*6):
    # One Q1 cell and synthetic markers. Deliberately choose a non-B1 mass.
    N, _, h = basis()
    corners = np.indices((2,2,2)).reshape(3,-1).T[[0,4,2,6,1,5,3,7]]
    ijk = corners + [16, 2, 4]
    ids = np.ravel_multi_index(ijk.T, [33,7,9])
    p = ijk*h+[-1.,-1.,-13.]
    x = p+[0.,1.2,0.]
    markers = N @ p
    fractions = np.array([.60,.15,.10,.07,.08,0,0,0,0,0])
    M = np.array([[100000.,0.],[0,-100000.]])
    g = dict(x=x,e=np.arange(8)[None,:],gauss=np.tile(fractions,(1,8,1)),M=M,
             mass=np.full(8,50.),ids=ids,pcb_markers_mm=markers,
             battery_markers_mm=markers,shell_markers_mm=markers,static_ok=True)
    raw = np.zeros((NFRAMES,25)); raw[:,0]=np.arange(NFRAMES)
    t = np.zeros((NFRAMES,22)); mag = np.zeros((NFRAMES,14))
    t[:,0] = mag[:,0] = SAMPLE_MS*np.arange(NFRAMES)/1000
    t[:,1] = g['mass'].sum()*1e-6
    r = np.zeros((NFRAMES,3))
    for idx,d in [(0,dx),(2,dz)]:
        r[:,idx] = np.interp(raw[:,0],np.arange(START,LAST+1,FPC),np.cumsum([0,*d]))
    raw[:,1:] = np.repeat(np.rint(r*1e6),8,axis=1)
    t[:,2:5] = (x.mean(0)+r)*t[:,1,None]/1000
    t[:,5:7] = (fractions[1:3] @ M)*h.prod()*1e-9
    t[:,7] = t[:,1]*9.81
    t[1,7] *= 3
    t[:,8] = t[:,7]*.4
    t[:,9] = t[:,7]*.042
    t[:,12:14] = fractions[3:5]*h.prod()*1e-9
    return g,raw,t,mag


def test_motion_screen():
    a = synthetic(dx=(-.3,.5,1.,1.,1.,1.))
    report = screen(*a)
    json.dumps(report,allow_nan=False)
    assert report['eligible'] and report['status']=='eligible', report['failed']
    np.testing.assert_allclose(report['S6_mm'],4.2)
    np.testing.assert_allclose(report['cycles'][0]['backtrack_mm'],.3)
    np.testing.assert_allclose(report['cycles'][0]['cop_ref_min_mm'],42.)
    np.testing.assert_allclose(report['cycles'][0]['share_low_x_impulse'],.4)
    assert report['cycles'][0]['from_ms']==300 and report['cycles'][-1]['to_ms']==1200
    assert all(len(row['contact_trace']['N_mg'])==FPC+1 for row in report['cycles'])
    assert report['peak_roll_deg']<1e-10
    a = synthetic(dx=(0,)*6)
    q = screen(*a)
    assert q['status']=='not_eligible' and q['S6_mm']==0 and 'net' in q['failed']
    q = screen(*synthetic(dx=(-1,)*6))
    assert not q['eligible'] and q['S6_mm']<0
    q = screen(*synthetic(dx=(1,1,1,1,.2,.3)))
    assert not q['eligible'] and 'steady' in q['failed']
    g,r,t,m = synthetic(dz=(.4,.4,0,0,0,0))
    t[:,14]=.005*t[:,7]
    q=screen(g,r,t,m)
    assert q['sustained_slide'] and not q['checks']['side'] and 'net' not in q['failed']
    np.testing.assert_allclose(q['slip_mm'],4.5)
    g,r,t,m = synthetic()
    t[START+FPC-1:START+FPC+1,7:10]=0
    q=screen(g,r,t,m)
    assert 'flight' in q['failed'] and q['cycles'][0]['contact_trace']['cop_ref_X_mm'][-1] is None
    json.dumps(q,allow_nan=False)
    g,r,t,m = synthetic()
    m[LATE:,2]=.1*t[LATE:,7]
    m[LATE:,5]=.03*t[LATE:,7]
    t[LATE:,7:10]*=.87
    q=screen(g,r,t,m)
    np.testing.assert_allclose([q['momentum_support_mg'],q['steady_support_mg']],[.87,.87])
    t[-1,15]=t[-1,1]*9.81*.6*.05
    np.testing.assert_allclose(screen(g,r,t,m)['momentum_support_mg'],.92)
    t[-1,15]=t[-1,1]*9.81*.6*.35
    assert 'mean_support' in screen(g,r,t,m)['failed']
    g,r,t,m=synthetic()
    del g['shell_markers_mm']
    q=screen(g,r,t,m)
    assert 'penetration' in q['pending'] and q['status']=='incomplete' and not q['eligible']
    r[7,0]=0
    try:
        screen(g,r,t,m)
    except (ValueError,AssertionError):
        pass
    else:
        raise AssertionError('bad NODE order accepted')
    print('PASS synthetic: six cycles, rest, reverse, slowing, slip, unloaded boundary, support, pending, trace integrity.')


if __name__=='__main__':
    test_motion_screen()
