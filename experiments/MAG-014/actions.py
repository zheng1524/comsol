"""One feasible scalar move, geometry-only scale selection. No dynamics in fitting."""
from reverse import *
from metric import *
PLAN=OUT/'plans'
GUARD=np.array([0.,*frozen()['guard'][1:]])
def inputs(tag):
    if tag==A:return observations(tag)
    z,f=fields(tag);t=trajectory(tag)
    mask=patch_mask(dict(first=160,patch=t['patch'][160:],mass=t['mass']),np.array(z['Q'][1]))['chosen']
    return dict(material=f,rigid=z,chosen=mask)
def physical_delta(f,t):
    samples=[]
    for u,v in zip(f,t):
        p,w=area_samples(u)
        signed=surface_displacement(u,v,p)
        samples.extend([w**.5*signed])
    return np.concatenate(samples)
def shell(b,q):
    raw=b.fields[0]+b.move(q)[0]
    def repaired(z):
        f=raw+z*b.guard;new=demould(f)
        return np.where((f<=0)&(new>0),new,f)
    def err(z):
        f=repaired(z);return volume(f)-window(f,b.c,n=36)[0]-VQ.sum()-13200
    offset=brentq(err,-.45,.45,xtol=1.e-10)
    return [repaired(offset),*b.fields[1:]],[offset,0.]
def occupied(b,f):
    z=np.clip(f/.72,-1,1)
    q=.5+.5*z+np.sin(np.pi*z)/(2*np.pi)
    q[(rigid(XYZ,[np.zeros(3),b.c])[2]<0).reshape(SH)]=0
    return H**3*q
def cosine(a,b):return dot(a,b)/max(np.linalg.norm(a)*np.linalg.norm(b),1e-24)
def load_m2():
    o=inputs(A);s=Space(o)
    u,w,_=predictor(o,s,load(C/'model.npz'))
    np.testing.assert_allclose(u,load(C/(A+'.npz'))['direction'],rtol=1.e-8,atol=1.e-12)
    return w

def fit(s,g0,label,parent,body=False,target=.011,verified=(),gs=None,G=None,scalar=None):
    assert target<=.011
    a0=unitvec(g0);f=s.f;z=s.z;hist=[]
    names=[n for n in NAMES if n in verified and n!='D']
    idx=[NAMES.index(k) for k in names]
    risk=np.asarray(result(parent)['outputs'])
    bounds=np.maximum(0.,GUARD-risk)
    limit=.10
    scale=.55;allow=target
    kkt={};correction=np.zeros(4)
    for it in range(12):
        x=scale*a0
        d,kkt=project(x,[G[i] for i in idx],[bounds[i]-correction[i] for i in idx])
        q=s.controls(d)
        if body:t,repair=shell(s.b,q)
        else:t,repair=apply(s.b,q)
        geo=inspect(t,z['Q']);match=correspondence(f,t)
        event=dict(scale=scale,reason=geo['reason'],matched=match['matched'],repair=repair)
        hist.append(event)
        if not geo['ok'] or not match['matched']:
            scale*=.7;allow*=.8;continue
        if body:
            assert hashes(f)[1:]==hashes(t)[1:]
            rms,stats=sizes(f[:1],t[:1])
        else:rms,stats=sizes(f,t)
        peak=max(j['peak'] for j in stats)
        event.update(rms=rms,peak=peak)
        if peak>limit:
            scale*=.985*limit/peak;allow=min(allow,.985*rms*limit/peak)
            correction*=0;continue
        if abs(rms-allow)>.00008:
            scale*=allow/rms;correction*=0;continue
        pred0=G@d
        raw=s.b.move(q)
        repaired=np.subtract(t,f)
        pred=np.array([dot(g,repaired) for g in gs]) if gs is not None else np.atleast_1d(pred0)
        event.update(prediction=pred)
        if idx:
            # First solve exact halfspaces, then compensate for positive repair leakage only.
            extra=np.maximum(pred-pred0,0)
            bad=[i for i in idx if pred[i]>bounds[i]+[0,1e-11,1e-8,1e-10][i]]
            if bad:
                correction[bad]=np.maximum(correction[bad],extra[bad]*1.01)
                event.update(repair_correction=correction.copy());continue
        break
    else:
        put(PLAN/(label+'_geometry_failure.json'),dict(history=hist));raise RuntimeError('no feasible geometry '+label)
    raw_fields=[a+v for a,v in zip(f,raw)]
    nf=1 if body else 3
    before=physical_delta(f[:nf],raw_fields[:nf]);after=physical_delta(f[:nf],t[:nf])
    rec=dict(tag=label,parent=parent,body=body,scale=scale,norm=np.linalg.norm(d),target=target,rms=rms,peak=peak,
        control_cos=cosine(d,x),signed_surface_cos=cosine(before,after),surface_relative_repair=np.linalg.norm(after-before)/np.linalg.norm(before),
        field_cos=cosine(np.array(raw),repaired),geometry=geo,stats=stats,history=hist,source=hashes(f),hashes=hashes(t),prediction=pred,
        linear=pred0,projection=kkt,indices=idx,active=[names[i] for i in kkt['active']],baseline=risk,
        bound=bounds,extra_bound=correction,derivative=G@unitvec(d),keys=s.keys,
        compensation=repair,actual_change=[np.linalg.norm(a) for a in repaired],frozen_cores=hashes(f)[1:]==hashes(t)[1:])
    if scalar is not None:
        fixed=s.pull(scalar)
        rec.update(q_linear=fixed@d,q_measured=dot(scalar,occupied(s.b,t[0])-occupied(s.b,f[0])),
                   q_relative=dot(scalar,occupied(s.b,t[0])-occupied(s.b,f[0]))/(np.linalg.norm(fixed)*np.linalg.norm(d)),
                   orthogonality=cosine(fixed,d))
    parts={}
    for k,v in q.items():
        i,u=s.b.weights[k]
        if gs is not None:parts[k]=[dot(v,s.b.pull(k,g[i])) for g in gs]
        else:
            m={j:h*(j==k) for j,h in q.items()}
            parts[k]=G@s.vec({j:m[j]*w for j,w in s.W.items()})
    rec['parts']=parts;rec['repair_contribution']=pred-sum(np.atleast_1d(a) for a in parts.values())
    return rec,t,d
def register(fitted):
    rec,t,d=fitted;tag=rec['tag'];p=PLAN/(tag+'.json')
    if p.exists():
        assert read(p)['hashes']==rec['hashes'];return read(p)
    save(tag,rec['parent'],t,rec['geometry'])
    pack(p.with_suffix('.npz'),d=d)
    record(p,rec)
    log('plan',tag,'scale',rec['rms'],'peak',rec['peak'],'pred',rec['prediction'],'active',rec['active'])
    return read(p)
def matched(pair):
    a,b=[p[0]['rms'] for p in pair]
    return abs(a-b)/max(a,b)<=.05
def dplan():
    assert read(C/'score.json')['D']
    s=Space(inputs(A));m=load(C/(A+'_graded.npz'));v=m['M2']
    np.testing.assert_allclose(s.field(grads(A,['D'])['D']),m['g'],rtol=1.e-7,atol=1.e-10)
    scalar=load_m2()
    def make(k,target):return fit(s,m[k],'D_'+k,A,True,target,G=m['g'][None,:],scalar=scalar)
    pair=[make(k,.011) for k in ('M3','M2')]
    if not matched(pair):
        t=min(p[0]['rms'] for p in pair)
        pair=[make(k,t) for k in ('M3','M2')]
    assert matched(pair)
    for p in pair:register(p)
def dmore(k):
    s=Space(inputs(A));m=load(C/(A+'_graded.npz'));v=m['M2']
    t=read(PLAN/'D_M2.json')['rms']
    x=m['M0'] if k=='M0' else m['g']-v*(v@m['g'])
    if k!='M0' and np.linalg.norm(x)<.15*np.linalg.norm(m['g']):return None
    rec=fit(s,x,'D_'+k,A,True,min(t,.011),G=m['g'][None,:],scalar=load_m2())
    if abs(rec[0]['rms']/t-1)>.05 or (k=='perp' and abs(rec[0]['q_relative'])>.05):
        put(PLAN/('D_'+k+'_skipped.json'),rec[0]);return None
    return register(rec)
