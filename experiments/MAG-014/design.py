from coordinates import *
from archive import NAMES
from observations import actual
from material import Grid
hashes=digest_fields
def frozen():return read(OLD/'study/frozen.json')
def path(tag):return OUT/'design'/(tag+'.json')
def result(tag):return read(OUT/'runs'/(tag+'.json'))
def fields(tag):
    p=path(tag)
    if tag in (SRC,A,TGT,SRC+'_B'):
        f,z,conf=actual(tag)
        d=read(OLD/'study/design'/(tag+'.json'))
        assert conf==S and all(d['z'][k]==z[k] for k in z) and hashes(f)==d['hashes']
        if not p.exists():put(p,dict(id=tag,parent=None,z=d['z'],geometry=d['geometry'],hashes=d['hashes'],from_manifest=tag))
        return d['z'],list(f)
    d=read(p);z,f=fields(d['parent'])
    if 'probe' in d:
        _,u=fields(d['probe'])
        v=np.subtract(u,f);h=d['scale']
        v[abs(np.asarray(f))<=abs(h)*abs(v)]=0
        f=[x+y*h for x,y in zip(f,v)]
    elif 'towards' in d:
        _,u=fields(d['towards'])
        f=[a+(b-a)*d['scale'] for a,b in zip(f,u)]
    elif not p.with_suffix('.npz').exists():
        f=list(load(ROOT/'next_start'/tag/'material.npz')['a'])
    else:
        q=load(p.with_suffix('.npz'))
        for i,t in enumerate(f):
            if str(i) in q:t.flat[q['idx'+str(i)]]=q[str(i)]
    assert hashes(f)==d['hashes'] and d['z']==z
    return z,f
def save(tag,parent,t,geo,**kw):
    z,f=fields(parent)
    assert geo['ok']
    p=path(tag)
    if p.exists():
        assert read(p)['hashes']==hashes(t);return
    if 'towards' not in kw and 'probe' not in kw:
        a={}
        for i,(x,y) in enumerate(zip(f,t)):
            idx=np.flatnonzero(x!=y).astype('i4')
            if len(idx):a['idx'+str(i)]=idx;a[str(i)]=y.ravel()[idx]
        pack(p.with_suffix('.npz'),**a)
    put(p,dict(id=tag,parent=parent,z=z,hashes=hashes(t),geometry=geo,created=now(),**kw))
def model(tag):
    z,f=fields(tag);return Grid(z,S['mu']['ABS'],f)
