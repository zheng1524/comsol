from plane import *
from pilot import sample
def check():
    path=OUT/'plane_check.json'
    if path.exists():
        assert read(path)['model']==fingerprint('common geometry solid material mechanics plane')
        return
    d,f,hard=sample()
    m=Grid(d,.55,f);p=Plane(m)
    tests={}
    for label,mu,mode,n in [('idle',.55,1,125),('noB',.55,2,3500),('low',.18,2,3500),('freeX',0.,0,16000)]:
        with charge('plane_'+label,'test2',n) as row:
            y=solve2(p,mu,n,mode)
            row['actual_steps']=y['steps']
            assert y['ok']
        tests[label]=dict(drift=np.ptp(y['cm'][:,0]),det_min=y['stats'][:,0].min(),maxima=y['stats'][:,1:].max(0),final=y['R'][-1])
    assert tests['freeX']['drift']<1e-7 and tests['idle']['drift']<1e-9
    assert abs(tests['noB']['drift']-tests['low']['drift'])>1e-8
    data=dict(tag='3109_007',hard_mg=hard['mg'],planar_mg=p.mass.sum()+p.mb.sum(),solid_mg=m.total,
          plane_volume=p.volume,stiffness=p.prop[:,0].sum(),moment_Am2=p.prop[:,2:].sum(0)*1e-6,
          relative_mass=(p.total-hard['mg'])/hard['mg'],checks=tests,model=fingerprint('common geometry solid material mechanics plane'))
    put(path,data);log('plane check',data['relative_mass'])
if __name__=='__main__':
    with exclusive():check()
