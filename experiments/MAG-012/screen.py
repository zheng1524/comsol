"""Every proposed design, whether feasible or not, consumes one ordinal. No replacements."""
from geometry import *
from plane import *
from metrics import *
from concurrent.futures import ThreadPoolExecutor
from collections import Counter

P=OUT/'proposals'
B=OUT/'batches'
model=fingerprint('common solid geometry material mechanics plane metrics')
def get(i):return read(P/(i+'.json'))
def ident(seed,n):return f'{seed}_{n:03d}'
def candidate(s,n,z,p=None,op='new',**kw):
    i=ident(s,n)
    return dict(id=i,z=z,seed=s,n=n,parent=p['id'] if p else None,root=p['root'] if p else i,
                depth=p['depth']+1 if p else 0,op=op,**kw)

def evaluate(item):
    tag=item['id']
    path=P/(tag+'.json')
    key=digest([item,model])
    if path.exists():
        old=read(path)
        assert old['key']==key
        return old
    t=time.perf_counter()
    rec=dict(item,key=key,model=model,eligible=False,numeric=False,J=None)
    z=deepcopy(item['z'])
    fields,geo=decode(z)
    rec.update(geometry=geo,state=geo['reason'])
    if fields is not None:
        if item['parent']:
            p=get(item['parent'])
            parent=decode(p['z'])[0]
            rel=correspondence(parent,fields)
            rec.update(mapping=rel)
            if rel['matched']:
                old=z['angles'].copy()
                for j,k in enumerate(rel['old_for_new']):z['angles'][j]=old[k]
            else:rec['structural']=True
            del parent
        rec['z']=z
        m=Grid(z,.55,fields);rec['model_info']=m.info()
        a=Plane(m);del m
        runs={}
        for ground,mu in S['mu'].items():
            name=tag+'_2'+ground
            body=OUT/'tracks'/(name+'.npz')
            report=LOC/(name+'.json')
            if report.exists():
                old=read(report)
                assert old['key']==key and body.exists()
                runs[ground]=old['run']
                continue
            with charge(name,'P') as cost:
                y=solve2(a,mu)
                cost['actual_steps']=y['steps']
                run=summarize(a,y,geo['spans'][0])
                save_track(body,a,y)
                runs[ground]=run
                put(report,dict(key=key,run=run))
        ok=all(q['numeric'] for q in runs.values())
        passed=all(q['usable'] for q in runs.values())
        rec.update(runs=runs,eligible=passed,numeric=ok,legacy=all(q['legacy'] for q in runs.values()),
                   state='ok' if passed else '|'.join(k+'_'+v for k,u in runs.items() for v in u['issues']))
        if all(q['D'] is not None for q in runs.values()):rec['J']=min(q['D'] for q in runs.values())
    rec.update(seconds=time.perf_counter()-t,finished=now())
    put(path,rec)
    log(tag,rec['state'],rec['J'],round(rec['seconds'],2))
    return rec

def first_plan():
    path=B/'starts.json'
    if path.exists():
        plan=read(path);assert plan['model']==model
        return plan
    plan=dict(model=model,random={},rows=[],created=now())
    for s in S['seeds']:
        r=np.random.default_rng(s)
        plan['rows']+=[candidate(s,n,birth(r)) for n in range(32)]
        plan['random'][str(s)]=r.bit_generator.state
    plan['rows'].sort(key=lambda x:(x['n'],x['seed']))
    put(path,plan)
    return read(path)
def initial():
    assert read(OUT/'pilot.json')['ok'] and read(OUT/'pilot.json')['model']==physics
    assert read(OUT/'plane_check.json')['model']==fingerprint('common geometry solid material mechanics plane')
    plan=first_plan();done=[]
    with ThreadPoolExecutor(max_workers=S['threads']) as pool:
        for q in pool.map(evaluate,plan['rows']):
            done.append(q['id'])
            put(LOC/'start_progress.json',dict(model=model,completed=done,random=plan['random'],archive=None,updated=now()))
    log('initial',Counter(get(i)['state'] for i in done))
    return [get(i) for i in done]
if __name__=='__main__':
    with exclusive():initial()
