"""Decision and resource accounting tests. In-memory vectors only. No physics or file writes."""
from axis18 import *
from copy import deepcopy

def fixture(n,x,h,dx=1.2,dz=.06,fail=False):
    m=dict(name=n,level='L',root='A',rig=dict(h=h,x=x,z=0,T=180,boot='P'),solved=True,
           roll=1.,peak=4.,fail=['impact'] if fail else [],strict_internal_steps=True)
    m['full']=dict(cycles=[[dx,dz,dx,dz]]*2,angle_error=0.,heading_max=0.,yaw_delta=0.,
        X=dx,Z=dz,bx=dx,bz=dz,body_angle=float(np.degrees(np.arctan2(dz,dx))),effZ=.2)
    return m
def test():
    r=fixture('C01',10,70)
    assert row(r)['clean'] and row(r)['positive']
    r['full']['cycles'][0]=[.99,0,.99,0]
    assert not row(r)['clean']
    m=fixture('C01',10,70,-1.2)
    assert row(m)['clean'] and not row(m)['positive']
    assert not row(fixture('xx',10,70,1.,.4))['aligned']
    assert not row(fixture('xx',10,70,1.,0,True))['usable']
    m=fixture('C01',10,70)
    m['full']['cycles'][0]=[-1.,0,-1.,0]
    assert not row(m)['usable']
    m=fixture('V01',10,70)
    m['level']='H';m['full']['cycles']*=3
    m['full']['cycles'][0]=[.95,.01,.95,.01]
    assert not row(m)['clean']
    pts=[(10,70)]+[(10+i,70+j) for i,j in OFFSETS]
    pool={p:row(fixture(f'C{j:02d}',*p)) for j,p in enumerate(pts,1)}
    assert cross(pool,pts[0])['qualified']
    for point in pts[1:]:
        bad=deepcopy(pool);bad[point]=row(fixture('C11',*point,dx=1.6))
        assert not cross(bad,pts[0])['spatial']
        bad.pop(point)
        assert not cross(bad,pts[0])['complete']
    for mode in ['good','short','back','unsafe','rough','incomplete','asymmetric']:
        seen=set();data={}
        req=dict(level='L',batch=A['initial'])
        for j in range(30):
            for n,root,h,x,z,T in req['batch']:
                assert z==0 and root=='A' and T==180 and (x,h) not in seen and n not in data
                seen.add((x,h))
                dx={'short':.64,'back':-1.25,'rough':.5 if x%2 else 1.3,'asymmetric':1.2 if x>80 else -.2}.get(mode,1.2)
                a=fixture(n,x,h,dx=dx,fail=mode=='unsafe')
                if mode=='incomplete':a.update(solved=False,fail=['completion'])
                data[n]=row(a)
            req=pick(data,req.get('focus'))
            if req['level']!='L':break
        assert len(seen)<=A['search_cap']
        if mode in ('unsafe','incomplete'):assert req['level']=='end'
        else:
            assert req['level']=='H' and req['window']['complete']
            g=req['window']
            if mode in ('good','asymmetric'):assert g['positive'] and g['qualified'] and len(seen)==6
            if mode=='back':assert not g['positive']
            if mode in ('short','rough'):assert not g['targets']
        print(mode,len(seen),req['level'],req.get('center'))
    print('pass: signed cycles, drift, turning, contact, missing neighbors, cross, fixed lateral placement and allocation')
if __name__=='__main__':test()
