"""Pure decision-rule tests. No COMSOL solves or writes to experimental evidence."""
from height18 import *
from copy import deepcopy
def fixture(x=1.1):
    y=dict(rig=dict(h=81,x=58,z=12,T=180,boot='P'),name='unit',root='A',level='L',solved=True,fail=[],
           roll=2,peak=3,strict_internal_steps=True)
    y['full']=dict(cycles=[[0.,x,0.,x],[0.,x,0.,x]],angle_error=0.,heading_max=0.,yaw_delta=0.,
            X=0.,Z=x,bx=0.,bz=x,body_angle=90.,effZ=1.)
    return y
def run_tests():
    p=fixture();a=summarize(p)
    assert a['candidate'] and not a['min_X']
    e=fixture()
    e['full']['cycles']=[[0.,.99,0.,.99],[0.,1.15,0.,1.15]]
    assert not summarize(e)['millimeter']
    e=fixture();e['full']['cycles'][0]=[0.,-1.1,0.,-1.1]
    assert not summarize(e)['candidate']
    e=fixture();e['fail']=['impact']
    assert not summarize(e)['candidate']
    e=fixture();e['full']['heading_max']=50.
    assert not summarize(e)['candidate']
    k=lane(a)
    pool={(k,h):dict(deepcopy(a),name='v'+str(h),h=h) for h in range(80,83)}
    assert region(pool,k,81)['qualified']
    assert region(pool,k,80) is None
    trial=deepcopy(pool)
    trial[k,80]['world']=[1.4,1.4]
    assert not region(trial,k,81)['spatial']
    test=deepcopy(pool);test[k,82]['aw'][0]=106.
    assert not region(test,k,81)['spatial']
    q=fixture();q['level']='H';q['full']['cycles']*=3;q['full']['cycles'][0]=[0.,.99,0.,.99]
    assert not summarize(q)['millimeter']
    # Check allocation and stopping without persisting any test fixtures.
    observed={n:a for n,a in load_scores().items() if n.startswith(('L','H'))}
    for kind in ('short','fail','good'):
        results=dict(observed)
        batch=OPT['initial'];level='L'
        for i in range(40):
            for n,root,h,x,z,t in batch:
                obj=dict(a,name=n,level=level,root=root,x=x,z=z,T=t,h=h)
                if kind=='fail':obj.update(physical=False,solved=False,candidate=False,repeatable=False)
                if kind=='short':obj.update(min_world=.88,candidate=False,millimeter=False)
                assert n not in results
                results[n]=obj
            action=create_action(None,results);batch=action['batch'];level=action['level']
            if level=='end':break
        assert level=='end'
        assert len(index(results,'L'))<=48 and len(index(results,'H'))<=5
        if kind=='good':
            assert vertical(index(results,'H'))
            assert around(index(results,'L'),vertical(index(results,'H'))[0])['qualified']
    print('pass: cycle minimum, direction, impact, heading, matched neighbors, startup, traversal and caps')
if __name__=='__main__':run_tests()
