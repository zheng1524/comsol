"""Independent hard-phase checks. These raster labels never enter the solver."""
import time
import numpy as np
from scipy.ndimage import label
from mapping import OUT,put,SEEDS,centers,xyzgrid
from implicit_reference import envelope0,component,package
from boundary import skin,eval_rbf,refskin,magnets,materials,check
from trials import qload

def labels(p,g,q):
    env=envelope0(p,g)+eval_rbf(p,centers(g)[0],q['body'])>=0
    b,t=package(p,g,q['pose'])
    pos,neg=[component(p,g,i,q[k])>=0 for i,k in enumerate(('plus','minus'))]
    b=b>=0
    void=env&(t>0)&~b
    assert not np.any((pos|neg|b)&~env)
    assert not np.any((pos&neg)|((pos|neg)&(b|void)))
    a=np.where(env,1,0).astype('u1')
    for j,d in enumerate((pos,neg,b,void)):a[d]=j+2
    return a

def examine(name,tag,h=.18):
    g=SEEDS[name]
    q=qload(OUT/'designs'/(tag+'.json'))
    axes=[np.arange(lo,hi,h) for lo,hi in [(-.88,48.5),(-.82,15.5),(-8.8,8.81)]]
    shape=tuple(map(len,axes))
    a=np.empty(shape,'u1')
    for i in range(0,len(a),8):
        aa=axes[0][i:i+8]
        a[i:i+8]=labels(xyzgrid([aa,*axes[1:]]),g,q).reshape(-1,*shape[1:])
    # Six-connected gel, each insert, and port. Exterior plus aperture must
    # be one connected component; a sealed void would break this test.
    count=[label(a==i)[1] for i in range(1,6)]
    outside=label((a==0)|(a==5))[1]
    assert count==[1]*5 and outside==1
    assert all(not a.take([0,-1],k).any() for k in range(3))
    under={}
    for i,part in enumerate(('shell','plus','minus')):
        phase=(a>0) if not i else (a==i+1)
        segments=(phase[:,:,1:]&~phase[:,:,:-1]).sum(2)
        under[part]=int(np.count_nonzero(segments>1))
    ref,_,_=refskin(name,.145)
    p=skin(g,ref,q['body'])
    err=abs(envelope0(p,g)+eval_rbf(p,centers(g)[0],q['body'])).max()
    spans=np.ptp(p,0)
    assert err<1e-8 and np.all(spans<=[50,16,16])
    c=check(name,np.concatenate(list(q[k] for k in ('body','plus','minus','pose'))))
    vol=magnets(g,q)
    gel=materials(name,q,.145)[0]-vol.sum()
    assert c['feasible'] and abs(gel-4680)<.01 and abs(vol.sum()-1404)<1e-5
    return dict(label_pitch_mm=h,counts_gel_plus_minus_case_port=count,
        components_exterior_with_port=outside,split_Z_rays_with_multiple_segments=under,
        spans_0p145_mm=spans,phi_abs_max=err,gel_0p145_mm3=gel,magnet_mm3=vol,
        clearance= c['cover_mm'])

if __name__=='__main__':
    t=time.perf_counter()
    report={}
    for name,count in [('U0',3),('H12p',1)]:
        for i in range(count+1):
            tag=f'{name}_{i}'
            r=report[tag]=examine(name,tag)
            print(tag,r['split_Z_rays_with_multiple_segments'],r['spans_0p145_mm'],r['gel_0p145_mm3'],flush=True)
    put(OUT/'solids.json',dict(checks=report,seconds=time.perf_counter()-t))
