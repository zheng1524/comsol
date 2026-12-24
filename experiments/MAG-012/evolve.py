"""One diagnostic batch per seed when every initial dual run fails.
The proposals and perturbations are frozen before observing any child motion.
"""
from selection import *
from solidrun import dual,label
from geometry import unit,randomq

scales={'A':[1.6,.44,1.35,.34,.026,.06],'M':[1.65,.50,.86,.33,.06,.075],
        'W':[1.35,.50,.89,.35,.05,.075],'V':[1.35,.50,.89,.35,.05,.075],
        'Q':[.9,.37,.3],'angles':8.5}

def symmetric(z,r,factor):
    return {k:r.choice([-1.,1.],size=np.shape(v))*scales[k]*factor for k,v in z.items()}
def shift(z,d,sign=1.):
    w={k:(np.asarray(v)+sign*d[k]).tolist() for k,v in z.items()}
    for k in 'AMWV':
        for a in w[k]:a[2]=max(.8,a[2]);a[3]=max(.5,a[3])
    w['angles']=[(a+180)%360-180 for a in w['angles']]
    return w

def structure(z,r):
    z=deepcopy(z)
    kind=str(r.choice(['add','delete','merge','split','direction','swap','transport','jump','layout','rotate']))
    k=str(r.choice(['A','M','W','V']))
    a=z[k];j=r.integers(len(a))
    if kind=='add':a.append(unit(r,k=='A',True))
    if kind=='delete':a.pop(j)
    if kind=='merge':
        x=np.array(a.pop(j))
        n=np.argmin(np.linalg.norm(np.array(a)[:,:2]-x[:2],axis=1))
        a[n]=((a[n]+x)*.5).tolist()
    if kind=='split':
        x=a[j];v=deepcopy(x);dx,dy=r.normal(0,[4.6,1.4])
        x[0]+=dx;x[1]+=dy;v[0]-=dx;v[1]-=dy;x[-1]*=.64;v[-1]*=.64;a.append(v)
    if kind=='swap':z['Q'].reverse()
    if kind=='layout':z['Q']=randomq(r)
    if kind in ('jump','transport'):
        u=z['Q'][r.integers(2)];dx=r.uniform(-10,10);dy=r.uniform(-2,2)
        if kind=='transport':
            for k1 in 'AMWV':
                for b in z[k1]:
                    factor=np.exp(-((b[0]-u[0])/12)**2)
                    b[0]+=dx*factor;b[1]+=dy*factor
        u[0]+=dx;u[1]+=dy
    if kind=='direction':z['angles'][r.integers(3)]=r.uniform(-180,180)
    if kind=='rotate':z['angles']=(np.array(z['angles'])+r.uniform(-46,46)).tolist()
    return z,kind+'_'+k if kind in ('add','delete','merge','split') else kind

def binof(q,sel):
    h=q.get('runs',{}).get('H')
    if not h or not h.get('numeric') or h['movement'] is None:return None
    return ''.join(str(x) for x in (np.array([h['movement'],h['spread']])>sel['splits']).sum(0))
def archive(rows,sel):
    arcs={str(s):{} for s in S['seeds']};decisions=[]
    for q in rows:
        arc=arcs[str(q['seed'])]
        cell=binof(q,sel);kept=False
        if q['eligible'] and cell is not None and (cell not in arc or get(arc[cell])['J']<q['J']-1e-12):
            arc[cell]=q['id'];kept=True
        decisions.append(dict(id=q['id'],cell=cell,kept=kept,archive=arc.copy(),
            reason='accepted' if kept else ('inferior' if q['eligible'] else q['state'])))
    return arcs,decisions
def parent(hist,arc,r):
    if arc:return get(arc[sorted(arc)[r.integers(len(arc))]])
    # No proxy fitness in the archive. Select among complete geometries only as diagnostics.
    pool=sorted([q for q in hist if q['J']!=None],key=lambda q:q['J'],reverse=True)
    return pool[r.integers(min(4,len(pool)))]
def batch():
    sel=freeze();dest=B/'diagnostic.json'
    sig=fingerprint('common geometry solid material mechanics plane metrics screen selection evolve')
    if dest.exists():
        plan=read(dest)
        assert plan['model']==sig
        return plan
    assert sel['batches']==1
    hist=[get(i) for i in sel['initial']]
    arcs,_=archive(hist,sel)
    plan=dict(model=sig,created=now(),rows=[],random={},front=[],initial_archive=arcs)
    for seed in S['seeds']:
        key=str(seed);r=np.random.default_rng()
        r.bit_generator.state=first_plan()['random'][key]
        group=[q for q in hist if q['seed']==seed]
        arc=arcs[key]
        rep=next((get(i) for i in sel['chosen'] if get(i)['seed']==seed),None)
        p=rep or parent(group,arc,r)
        d=symmetric(p['z'],r,S['probe_scale'])
        for n,sign in [(32,1),(33,-1)]:
            plan['rows'].append(candidate(seed,n,shift(p['z'],d,sign),p,'probe+' if sign==1 else 'probe-',direction=d))
        if rep:plan['front']+=[ident(seed,32),ident(seed,33)]
        # First batch uses the joint slot. There is no earlier pair to extrapolate.
        q=rep or parent(group,arc,r)
        u=symmetric(q['z'],r,.6*S['probe_scale'])
        plan['rows'].append(candidate(seed,34,shift(q['z'],u),q,'joint',direction=u))
        for i in range(3):
            q=parent(group,arc,r)
            v,kind=structure(q['z'],r)
            plan['rows'].append(candidate(seed,35+i,shift(v,symmetric(v,r,.15)),q,kind))
        for i in range(2):plan['rows'].append(candidate(seed,38+i,birth(r)))
        plan['random'][key]=r.bit_generator.state
    put(dest,plan)
    return read(dest)

def refresh(plan,phase):
    sel=freeze()
    ids=sel['initial']+[q['id'] for q in plan['rows'] if (P/(q['id']+'.json')).exists()]
    rows=[get(i) for i in ids];arcs,decisions=archive(rows,sel)
    put(OUT/'progress.json',dict(phase=phase,updated=now(),completed=ids,archive=arcs,decisions=decisions,
        random=plan['random'],plan_hash=digest(plan),config_hash=digest(S),model=plan['model'],
        cost={k:v for k,v in ledger().items() if k!='items'},lineage=[[q['id'],q['parent'],q['root']] for q in rows]))
    return rows

def search(front=False):
    plan=batch()
    for q in plan['rows']:
        if front and q['id'] not in plan['front']:continue
        evaluate(q)
        refresh(plan,'front' if front else 'search')
    if front:
        for i in freeze()['chosen']:
            tag=ident(get(i)['seed'],32)
            if all('runs' not in get(ident(get(i)['seed'],n)) for n in [32,33]):
                evaluate(next(q for q in plan['rows'] if q['id']==ident(get(i)['seed'],34)))
    return refresh(plan,'front' if front else 'analyze')

def follow():
    src=freeze()['chosen']
    tracked=[]
    for i in src:
        parent=get(i)
        options=[get(ident(parent['seed'],n)) for n in [32,33,34] if (P/(ident(parent['seed'],n)+'.json')).exists()]
        attempts=[q for q in options if q['parent']==i and 'runs' in q]
        if not attempts:raise RuntimeError('no projected update '+i)
        # Precedence is fixed by proposal order, not the gain or sign of motion.
        q=attempts[0]
        pair=options[:2]
        local=all(x.get('mapping',{}).get('matched') and x['eligible'] for x in pair) and parent['eligible']
        tracked.append(dict(base=i,child=q['id'],pair=[x['id'] for x in pair],matched=q['mapping']['matched'],
            slope_qualified=local,archive_accept=q['eligible'],gain=None if not(parent['eligible'] and q['eligible']) else q['J']-parent['J'],
            verdict='independent_baseline' if q['eligible'] else 'rejected',reason=q['state']))
    put(OUT/'follow.json',tracked)
    return tracked
if __name__=='__main__':
    with exclusive():
        search(True);log(follow())
