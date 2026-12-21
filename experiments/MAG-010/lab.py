"""Common conventions, immutable MAG-009 source, checkpoint reuse and cost accounting."""
import os,sys,time,datetime,json
from pathlib import Path
ROOT=Path(__file__).resolve().parent
BASE=ROOT.parent/'MAG-009-V2'
sys.path.insert(0,str(BASE))
os.environ['MAG009_OUT']='study'
for key in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):
    os.environ[key]='1'
import numpy as np
from mapping import (Grid,parts,flat,read,put,SEEDS,zero,rows,centers,CFG,S,DIMS,bay,xyzgrid)
from trials import qload
from mechanics import run_forward,PER,STRIDE,DT,STEPS,EPS,KW
from adjoint import backward
OLD=BASE/'study'
OUT=ROOT/os.getenv('MAG010_OUT','study')
LOC=ROOT/'local'/OUT.name
LOC.mkdir(parents=True,exist_ok=True)
OUT.mkdir(parents=True,exist_ok=True)
REV='d0b4d15b9bbfe8e95e3abaf5a3cb87bbc8e6c3b1'
HIST=Path(os.getenv('MAG009_CACHE',str(ROOT.parents[2]/'implicit-009-v2'/'experiments'/BASE.name/'scratch'/'study')))
F=40
assert PER//STRIDE==F and STEPS==8*PER

def stamp():
    return datetime.datetime.now().astimezone().isoformat(timespec='seconds')
def log(*args):
    print(' '.join(map(str,(stamp(),*args))),flush=True)
def path(tag,kind='runs',suffix='.json'):
    name=kind+'/'+tag+suffix
    return (OLD/name) if (OLD/name).exists() else OUT/name
def params(tag):
    return qload(path(tag,'designs'))
def track(tag):
    with np.load(path(tag,'tracks','.npz')) as d:return dict(d)
def score(tag):return read(path(tag))['J']
def xcm(tag):return track(tag)['cm'][:,0]
def profile(x):
    return np.diff(x[4*F:]).reshape(4,F).mean(0)
def mask(left=12,right=37):
    return ((np.arange(F)>=left)&(np.arange(F)<right)).astype(float)
def sections(x,w=None):
    if w is None:w=mask()
    a=profile(x)
    return np.array([a@(1-w),a@w])
def sources(w):
    a=np.r_[np.zeros(160),np.tile(w,4)*.25]
    return {i:z for i,z in enumerate(np.r_[0.,a]-np.r_[a,0.]) if z!=0}
def checkpoint(tag,m):
    """Use only compatible, full-precision checkpoints. Check position and COM against published evidence."""
    start=time.perf_counter()
    f=LOC/(tag+'.npz')
    if not f.exists() and path(tag).parent.parent==OLD:
        for p in (HIST,BASE/'scratch'/'study'):
            if (p/f.name).exists():f=p/f.name;break
    if f.exists():
        with np.load(f) as d:data=dict(d)
    else:
        log('rebuild',tag)
        data=run_forward(m)
        np.savez(f,**data)
        put(OUT/'rebuild'/(tag+'.json'),dict(forward_s=time.perf_counter()-start,steps=STEPS))
    assert int(data['stride'])==STRIDE and data['x'].shape==(321,len(m.nodes),3)
    assert np.max(abs(data['x'][0]-m.x0))<1e-11
    assert np.max(abs(data['R'][0]-m.R0))<1e-11
    assert np.max(abs(data['cm'][:,0]-xcm(tag)))<2e-8
    assert np.max(abs(data['cm']-(np.einsum('tni,n->ti',data['x'],m.mass)+m.mb*data['R'][:,0])/m.total))<2e-9
    return data

def reverse(m,d,tag,label,w):
    p=OUT/'gradients'/f'{tag}_{label}.json'
    if not p.exists():
        log('reverse',tag,label)
        start=time.perf_counter()
        g,st=backward(m,d,sources(w))
        assert np.isfinite(g).all()
        put(p,dict(g=g,weights=w,terms={str(i):v for i,v in sources(w).items()},
                   reverse_s=time.perf_counter()-start,**st))
        log('done',tag,label,read(p)['reverse_s'])
    r=read(p)
    np.testing.assert_allclose(r['weights'],w)
    return np.array(r['g'])

def grad9(tag):
    p=OLD/'gradients'/f'{tag}.json'
    return np.array(read(p)['g'])

def forward(tag,name,x,level='nominal'):
    """New 8T run from rest, keeping 009 physics and screens. No edits to 009."""
    assert not (OLD/'runs'/(tag+'.json')).exists()
    dest=OUT/'runs'/(tag+'.json')
    if dest.exists():
        np.testing.assert_allclose(flat(params(tag)),x,atol=1e-9,rtol=0)
        return read(dest)
    t=time.perf_counter()
    m=Grid(name,level).design(parts(x))
    put(OUT/'designs'/(tag+'.json'),m.q)
    log('forward',tag)
    start=time.perf_counter()
    d=run_forward(m)
    duration=time.perf_counter()-start
    cm=d['cm'][:,0]
    st=d['stats']
    Q=d['R'][:,3:]
    port=d['R'][:,0,1]-3.25*Q[:,1,1]
    valid=(st[:,0].min()>.5 and st[:,1].max()<1.6 and st[:,2].max()<.25 and
           Q[:,1,1].min()>0 and port.min()>0)
    r=dict(tag=tag,start=name,steps=np.diff(cm[160::40]),J=(cm[-1]-cm[160])/4,
           contribution=sections(cm),det_min=st[:,0].min(),det_max=st[:,1].max(),
           overlap=st[:,2].max(),bond=st[:,3].max(),valid=valid,dt=DT,
           nsteps=STEPS,forward_s=duration,with_setup_s=time.perf_counter()-t,**m.info())
    np.savez(LOC/(tag+'.npz'),**d)
    dest2=OUT/'tracks'
    dest2.mkdir(exist_ok=True)
    np.savez_compressed(dest2/(tag+'.npz'),cm=d['cm'],R=d['R'],stats=d['stats'],nodes=m.nodes,
          offset=m.offset,cell=m.cells,phases=m.V,displacement=np.rint((d['x'][::2]-m.x0)*1000).astype('i2'))
    put(dest,r)
    log('done',tag,r['J'],r['contribution'])
    return r
