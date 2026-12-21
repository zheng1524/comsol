"""Segmentation fixed by the observed sign changes of the 009 baseline only."""
from lab import *
from concurrent.futures import ThreadPoolExecutor
if __name__=='__main__':
    tag='U0_0'
    t0=time.perf_counter()
    a=profile(xcm(tag))
    stops=np.where((a<0)!=np.roll(a<0,1))[0]
    assert np.array_equal(stops,[12,37]) and np.array_equal(a<0,mask().astype(bool))
    m=Grid('U0').design(params(tag))
    d=checkpoint(tag,m)
    log('verified',tag,sections(d['cm'][:,0]))
    with ThreadPoolExecutor(2) as pool:
        f=pool.submit(reverse,m,d,tag,'plus',1-mask())
        b=reverse(m,d,tag,'minus',mask())
        g=f.result()
    G=grad9(tag)
    err=np.linalg.norm(g+b-G)/np.linalg.norm(G)
    assert err<1e-7
    result=dict(drift=score('U0_repeat')-score(tag),profile=a,edges=stops,contribution=sections(xcm(tag)),
             relative=err,peak=max(abs(g+b-G)),group_relative={k:np.linalg.norm(v)/np.linalg.norm(parts(G)[k])
             for k,v in parts(g+b-G).items()},elapsed_s=time.perf_counter()-t0)
    put(OUT/'phase.json',result)
    log('closure',err)
