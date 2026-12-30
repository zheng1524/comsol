"""Second readout of the same two archived marches. No change of step or of contact."""
from experiment import BASE, K, L, get_grid, drive, key, sha, js, np, time
from concurrent.futures import ThreadPoolExecutor
import common as c

def sample(tag):
    n,code=tag.split('-')
    p=BASE/'dense'/tag
    stamp=p.with_suffix('.json')
    if stamp.exists():
        assert js(stamp)['physics']==key and js(stamp)['sha']==sha(p.with_suffix('.npz'))
        return
    frozen=js(BASE/'runs'/(tag+'.json'))
    a,x,r,meta=get_grid(n)
    per,d,g=drive(code)
    assert per==5000 and frozen['grid']==meta['grid'] and frozen['physics']==key
    print('dense pass',tag,flush=True)
    start=time.time()
    step,y,stats,mon=K.solve(x,r,a,d,g,2*per,1)
    elapsed=time.time()-start
    assert step==8*per and np.isfinite(y).all()
    q=np.genfromtxt(BASE/'traces'/(tag+'.csv'),delimiter=',',names=True)
    residuals=[abs(y[::125,i]-q[k]).max() for i,k in enumerate(q.dtype.names[1:8])]
    residuals.append(abs(y[:-1:125,7]-q['N_over_W'][:-1]).max())
    assert max(residuals)<1.e-10
    z=y[2*per:-1,7]
    assert abs(np.mean(np.maximum(0.,.1-z)**2)-frozen['weak6_full'])<1.e-12
    v=np.maximum(0.,.1-z[-4*per:])**2
    score=v.reshape(-1,125).mean(0)
    assert abs(score[0]-frozen['weak2'])<1.e-12
    np.savez_compressed(p.with_suffix('.npz'),support2Tto8T=z)
    c.put(stamp,dict(source=tag,physics=key,grid=meta['grid'],step_ms=.024,sha=sha(p.with_suffix('.npz')),
         elapsed_s=elapsed,check_max=max(residuals),weak4_full=v.mean(),weak4_stride125=score[0],
         weak_each_cycle=v.reshape(4,-1).mean(1),weak4_min_ms=.024*(z[-4*per:]<.1).sum(),
         minimum4=z[-4*per:].min(),peak4=z[-4*per:].max()))
    print(tag,'original, dense',score[0],v.mean(),flush=True)

if __name__=='__main__':
    follow=js(BASE/'followup.json')
    (BASE/'dense').mkdir(exist_ok=True)
    assert __debug__ and len(list((BASE/'runs').glob('*.json')))+len(follow['dense'])<=follow['total_limit']
    assert time.time()-float((L/'t0').read_text())<4800
    with ThreadPoolExecutor(max_workers=2) as pool:
        list(pool.map(sample,follow['dense']))
