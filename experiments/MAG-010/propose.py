"""Phase probes. No new dynamics here. Write complete forecasts BEFORE the two paired tests."""
from functools import lru_cache
from lab import *
from bearing import bearing
from boundary import (skin,refskin,component_xyz,patches,lin,materials,conservation,check,TARGET)
from tangent import metric,metric_data,face_data

GROUPS=['cores','contact','other','case']
TARGET_MOVE=.060
def grads(tag='U0_0'):
    return np.array([read(OUT/'gradients'/(tag+'_'+label+'.json'))['g'] for label in ['plus','minus']])

@lru_cache(4)
def groups(name):
    ix=bearing(name+'_0')['indices']
    return dict(cores=np.arange(931,983),contact=ix,other=np.setdiff1d(np.arange(931),ix),case=np.arange(983,989))

@lru_cache(4)
def surface(name):
    g=SEEDS[name];z=zero(g)
    a,t,f=refskin(name,.56)
    r=skin(g,a,z['body'])
    p,n,w=face_data(r,t)
    c=bay(g,z['pose'])[0]
    w[(f[t[:,0]]==0)&(abs(p[:,0]-c[0])<3)&(abs(p[:,2])<4)]=0
    m=patches(lin(0,1,.025),np.linspace(-1,1,9),np.linspace(-1,1,11))[0]
    cp=[component_xyz(g,i,z[k],m) for i,k in enumerate(('plus','minus'))]
    b=xyzgrid([[-1,1]]*3)*DIMS/2
    return a,t,r,p,n,w,m,cp,b

def shift(name,x,summary=False):
    g=SEEDS[name]
    q=parts(x)
    a,t,r,p,n,w,m,cp,b=surface(name)
    dc=q['pose'][:3]
    _,R,_=bay(g,q['pose'])
    ds=skin(g,a,q['body'])-r
    dif=[ds]+[component_xyz(g,i,q[k],m)-cp[i] for i,k in enumerate(('plus','minus'))]+[b@(R-np.eye(3)).T+dc]
    sizes=[np.linalg.norm(v,axis=1).max() for v in dif]
    if not summary:return max(sizes)
    dn=(ds[t].mean(1)*n).sum(1)
    lobes={}
    for key,s in [('out',1),('in',-1)]:
        z=np.maximum(0,s*dn)*w
        k=np.argmax(s*dn*(w>0))
        lobes[key]=dict(peak=dn[k],point=p[k],volume=z.sum(),centroid=z@p/max(1e-15,z.sum()))
    return dict(peak=max(sizes),by_part=sizes,shell=lobes,
        corner_moves=[v[[0,98,-99,-1]] for v in dif[1:3]],pose=q['pose'])

def volume_repair(name,x,group):
    # Keep any small nonlinear correction within the test group, except the case:
    # port changes are balanced on the noncontact shell.
    C=conservation(name)
    h=1 if group=='cores' else 0
    ids=groups(name)['other' if group=='case' else group]
    u=np.zeros(989)
    u[ids]=C[h,ids]
    u/=C[h]@u
    d=x.copy()
    for _ in range(10):
        e=materials(name,parts(d),.36)-TARGET
        if max(abs(e))<2e-7:return d
        d-=e[h]*u
    raise ValueError(e)

def paired(name,group,g):
    ix=groups(name)[group]
    A=metric(name)[np.ix_(ix,ix)]
    v=np.linalg.solve(A,g[ix])
    if group!='case':
        c=conservation(name)[int(group=='cores'),ix]
        u=np.linalg.solve(A,c)
        v-=u*(c@v)/(c@u)
    d=np.zeros(989);d[ix]=v
    d*=.05/max(abs(v))
    scale=TARGET_MOVE/shift(name,d)
    both=[]
    for sign in (1,-1):
        z=d*scale*sign
        for _ in range(6):
            x=volume_repair(name,z,group)
            w=shift(name,x)
            if abs(w-TARGET_MOVE)<1e-6:break
            z*=TARGET_MOVE/w
        assert abs(w-TARGET_MOVE)<1e-5
        info=check(name,x,False)
        assert info['feasible'],(group,info)
        both.append(dict(x=x,repair=x-z,geometry=shift(name,x,True),cert=info))
    return both

def old_probes(G):
    rows=[]
    for c in read(OLD/'directions.json')['checks']:
        p,m=c['tags']
        h=flat(params(p))-flat(params(m))
        pred=G@h
        obs=sections(xcm(p)-xcm(m))
        err=(obs-pred)/np.maximum(abs(obs),1e-12)
        rows.append(dict(group=c['group'],tags=[p,m],prediction=pred,measured=obs,relative=err))
    return rows

def prepare():
    dest=OUT/'forecast.json'
    if dest.exists():
        log('Already frozen',dest);return
    name='U0'
    G=grads()
    entries={};choices={}
    for j,group in enumerate(GROUPS):
        rows=[]
        for stage in range(2):
            pos,neg=paired(name,group,G[stage])
            a,b=[G@r['x'] for r in (pos,neg)]
            # Contrast against equal response per unit time. Exclude net cancellation
            # by requiring a net signal alongside the contrast in the follow-up test.
            dd=(a-b)/2
            contrast=dd[1]-.625*dd.sum()
            rows.append(dict(group=group,target=stage,pos=pos,neg=neg,predictions=[a,b],
                             odd=dd,contrast=contrast))
            log(group,stage,'odd',dd,'contrast',contrast,'volume',pos['cert']['core_vol_mm3'])
        entries[group]=rows
        if j<2:
            # Choose the larger absolute phase-specific effect at equal displacement.
            pick=int(np.argmax([abs(r['contrast']) for r in rows]))
            choice=rows[pick]
            for sign in ['pos','neg']:
                cert=check(name,choice[sign]['x'])
                assert cert['feasible']
                choice[sign]['cert']=cert
            choices[group]=pick
    rules=dict(motion='Baseline speed switches at 12/40 and 37/40. Keep both windows fixed.',
          choice='Max abs(odd return - 25/40 odd total), one direction per family. Unit shown is the positive side.',
          tests='Both sides match signed forecasts; net and duty contrast exceed 3x even, repeat and half-dt changes. Shift either or both edges by one frame. Remove scaling and timing in the velocity waveform.',
          movement_budget=TARGET_MOVE)
    put(dest,dict(version=REV,created=stamp(),rules=rules,screen=old_probes(G),entries=entries,selection=choices))
    log('frozen',choices)
if __name__=='__main__':prepare()
