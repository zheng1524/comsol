"""Budgeted runs. Never score a prefix as a full trial, or extend a different design."""
from measure import *
from account import charge,ledger
from adjoint import backward
from concurrent.futures import ThreadPoolExecutor
from scipy.stats import rankdata
import threading
def parallel(func,items,n=3):
    with ThreadPoolExecutor(min(n,S['threads'])) as group:return list(group.map(func,items))

def cache(tag):return LOC/(tag+'.npz')
def checkpoint(tag,d):
    z=load(cache(tag))
    assert str(z['fingerprint'])==digest([d,S])
    return z

def integrate(m,d,tag,steps,prefix=None):
    if cache(tag).exists():return checkpoint(tag,d)
    tmp=LOC/(tag+'_partial.npz')
    z=checkpoint(prefix,d) if prefix else None
    if tmp.exists():
        z=load(tmp)
        assert str(z['fingerprint'])==digest([d,S])
    n=0 if z is None else (len(z['x'])-1)*STRIDE
    if n:
        assert np.array_equal(m.x0,z['x'][0]) and np.array_equal(m.R0,z['R'][0])
    def pulse(j,x,v,r,st):
        log(tag,'at',j//40,'T',round(st[:,0].min(),5))
        if j%80==0 and j*STRIDE<steps:
            pack(tmp,False,x=x,v=v,R=r,stats=st,stride=STRIDE,fingerprint=digest([d,S]))
    with charge(tag,'F',steps-n,m.level) as record:
        record['prefix_steps']=n
        y=run_forward(m,steps,prefix=z,pulse=pulse)
        pack(cache(tag),False,**y,fingerprint=digest([d,S]))
    if tmp.exists():tmp.unlink()
    return y

def run(tag,d,cycles=8,prefix=None,level='nominal'):
    dest=OUT/'runs'/(tag+'.json')
    if dest.exists():
        r=read(dest)
        assert r['hash']==digest([d,S]) and r['T']==cycles and r['level']==level
        return r
    m=Grid(d,level)
    try:z=integrate(m,d,tag,cycles*PER,prefix)
    except ArithmeticError as e:
        r=dict(tag=tag,design=d['tag'],hash=digest([d,S]),T=cycles,J=None,valid=False,reason=str(e),**m.info())
        put(dest,r);log('unstable',tag,r['reason']);return r
    r,sample=diagnostics(m,z)
    r.update(tag=tag,design=d['tag'],hash=digest([d,S]),T=cycles,prefix=prefix,finish=now())
    disp=np.rint(1000*(z['x'][::2]-m.x0))
    pack(OUT/'tracks'/(tag+'.npz'),cm=z['cm'],R=z['R'],stats=z['stats'],n=m.n,ids=m.ids,mass=m.mass,
         displacement=disp.astype('i2' if abs(disp).max()<32760 else 'i4'),**sample)
    put(dest,r)
    log('score',tag,r['valid'],r['J'],r['screen_J'],r['det_min'],r['penetration'])
    return r

def reverse(tag,diagnostic=False):
    rec=result(tag)
    if diagnostic:
        # Isolated response test of the exact 4T-ranked representative only.
        assert not read(OUT/'qualified.json')['selected']
        assert tag in [r['tag'] for r in read(OUT/'representatives.json').values()]
        assert result(tag+'_pre')['valid'] and not rec['valid'] and rec['checks']['finite']
        assert rec['J'] is not None and rec['T']==8
    else:assert rec['valid']
    fn=OUT/'gradients'/(tag+'.json')
    loc=LOC/('grad_'+tag+'.npz')
    d=design(tag)
    if loc.exists() and fn.exists():
        assert read(fn)['hash']==digest([d,S])
        g=load(loc)
        return [g[k] for k in sorted(g)]
    z=checkpoint(tag,d)
    m=Grid(d)
    assert len(z['x'])==321
    def progress(i):log('reverse',tag,i//40,'T left')
    with charge(tag,'R',40000):
        g,info=backward(m,z,{320:.25,160:-.25},progress)
        assert all(np.isfinite(x).all() for x in g)
        pack(loc,False,**{str(i):a for i,a in enumerate(g)})
        # Preserve full arrays locally, publish control derivatives + a downsampled diagnostic.
        pack(OUT/'gradients'/(tag+'.npz'),**{str(i):a[::2,::2,::2].astype('f') for i,a in enumerate(g)})
        put(fn,dict(tag=tag,hash=digest([d,S]),diagnostic=diagnostic,norms=[np.linalg.norm(a) for a in g],finished=now(),**info))
    return g

def screen():
    assert read(OUT/'pilot.json')['ok']
    chosen=read(BASE/'selection.json')
    def short(t):
        return run(t+'_pre',design(t),4)
    def extend(t):
        return run(t,design(t),8,t+'_pre')
    approved={}
    if not ORIGINAL:
        controls=parallel(short,['K1_037','K2_017'],2)
        before=[read(BASE/'original'/'runs'/(a['tag']+'.json')) for a in controls]
        put(OUT/'correction_check.json',[dict(tag=r['tag'],before=old['penetration'],
              after=r.get('penetration'),valid=r['valid']) for old,r in zip(before,controls)])
    if not ORIGINAL:parallel(short,[t for v in chosen.values() for t in v['chosen']],3)
    for k,item in chosen.items():
        rows=parallel(short,item['chosen'],3)
        valid=[r for r in rows if r['valid']]
        if not valid:
            approved[k]=dict(tag=None,reason='no valid 4T run');continue
        rank=np.array([rankdata([-r[key] for r in valid]) for key in ['deform','cop_span']]).T
        order=np.argsort(rank.mean(1),kind='stable')
        approved[k]=dict(tag=valid[order[0]]['design'],rank={r['design']:v for r,v in zip(valid,rank)})
        log('representative',k,approved[k])
    put(OUT/'representatives.json',approved)
    full=parallel(extend,[a['tag'] for a in approved.values() if a['tag']])
    put(OUT/'initial.json',{str(design(r['design'])['spec']['K']):r['tag'] for r in full if r['valid']})
def first_gradients():
    a=read(OUT/'initial.json')
    parallel(reverse,list(a.values())[:2],2)
if __name__=='__main__':
    if 'screen' in sys.argv:screen()
    if 'first' in sys.argv:first_gradients()
