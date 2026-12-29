"""Regression cases for continuous contact, transient artifacts, vetoes and attribution."""
from test_motion_screen import synthetic,screen
from stability import contact
import numpy as np
def set_force(t,i,r,x=42.):
    n=t[i,1]*9.81*r
    t[i,7]=n;t[i,8]=n*(.99 if x<50 else .01);t[i,9]=n*x/1000
def run():
    g,u,t,m=synthetic()
    # Smooth support at or slightly below 1 BW, including preload, must be allowed.
    t[:,7:10]*=.95;t[1,7:10]=t[0,7:10];m[:,2]=t[:,1]*9.81*.05
    from summarize import sweep
    assert screen(g,u,t,m)['route']=='CANDIDATE'
    set_force(t,400,2.85)
    report=screen(g,u,t,m);rows=sweep(report)
    assert len(rows)==9 and report['eligible'] and any(z['changed'] for z in rows)
    set_force(t,400,.95)
    set_force(t,311,1,80);set_force(t,312,1,20)
    assert screen(g,u,t,m)['eligible']
    # Distinguish a light transfer, a loaded transfer without a 3 BW peak and a rising load.
    set_force(t,311,.08,85);set_force(t,312,.14,14)
    assert contact(t)['passed']['loaded_transfer']
    set_force(t,311,1,85);set_force(t,312,2.1,14)
    d=contact(t);assert not d['passed']['loaded_transfer'] and d['passed']['impact_peak'] and d['passed']['impact_rise']
    g,u,t,m=synthetic();set_force(t,449,.11,86);set_force(t,451,2.8,14)
    s=screen(g,u,t,m)
    assert s['route']=='REPAIR_ONLY' and 'impact_rise' in s['failed'] and 'impact_peak' not in s['failed']
    assert s['stability']['metrics']['event_count']==1
    g,u,t,m=synthetic()
    for j in [301,450,1200]:set_force(t,j,4.2)
    s=screen(g,u,t,m)
    assert s['S6_mm']>0 and not s['eligible'] and 'impact_peak' in s['failed']
    assert len(s['stability']['events'])==3
    assert [e['cycle'] for e in s['stability']['events']]==[1,2,6]
    assert s['cycles'][0]['peak_N_ms']==301 and s['cycles'][1]['peak_N_ms']==450
    assert s['cycles'][-1]['peak_N_ms']==1200
    g,u,t,m=synthetic()
    for j,r,x in [(546,.145,85.86),(549,.268,27.64),(552,4.166,14.58)]:set_force(t,j,r,x)
    s=screen(g,u,t,m)
    assert all(k in s['failed'] for k in ('impact_rise','impact_peak','loaded_transfer'))
    assert abs(s['stability']['metrics']['rise_bw']-4.021)<1e-8
    g,u,t,m=synthetic();set_force(t,900,0)
    assert 'flight' in screen(g,u,t,m)['failed']
    for i in range(700,707):set_force(t,i,.045)
    assert not contact(t)['passed']['prolonged_unloading']
    g,u,t,m=synthetic()
    set_force(t,50,7.8)
    assert screen(g,u,t,m)['eligible']
    set_force(t,280,5.)
    assert screen(g,u,t,m)['route']=='HOLD'
    try:contact(t[::3])
    except ValueError:pass
    else:raise AssertionError('accepted 3 ms output')
    print('PASS: stable below weight, normal vs loaded transfer, early/late and cross-boundary impulses, missed-frame regression, flight, weak support, preload, stale samples.')
if __name__=='__main__':run()
