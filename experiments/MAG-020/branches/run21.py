"""Restartable COMSOL queue. A single controller owns the frozen K1 experiment."""
from search21 import *
import concurrent.futures as futures
import subprocess,traceback,shutil,time,msvcrt
ROUNDS=3
def note(action,**kw):
    state=dict(at=stamp(),pid=os.getpid(),action=action,**kw)
    put(TMP/'state.json',state);print(state,flush=True)
def snapshot(stage):
    try:
        note('collect',stage=stage)
        subprocess.run([sys.executable,'-B',str(HERE/'report21.py'),stage],cwd=HERE,check=True,timeout=2400)
    except Exception:
        note('report_retry_later',stage=stage);traceback.print_exc();return False
    try:
        with (TMP/'publication.log').open('ab') as f:
            subprocess.run(['pwsh','-NoProfile','-NonInteractive','-File',str(HERE/'publish21.ps1'),'-Stage',stage],
                stdout=f,stderr=subprocess.STDOUT,cwd=HERE,check=True,timeout=540)
        return True
    except Exception:
        note('push_retry_later',stage=stage);traceback.print_exc();return False
def watch(xs):
    group=[]
    for q in xs:
        n=q['name']
        if n in REF:continue
        p=PLAN/(n+'.json')
        if p.exists():
            prev=read(p)
            assert prev['level']==q['level'] and np.allclose(prev['shape'],q['shape'],atol=1.e-7,rtol=0)
            q=prev
        if (MET/(n+'.json')).exists():
            if not (B/'summary'/f'{n}.json').exists():checkpoint(n)
            continue
        if any(y['name']==n for y in group):continue
        group.append(q)
    while group:
        take=1 if group[0]['level']=='H' or len(group)==1 or group[1]['level']=='H' else 2
        pending=group[:take];group=group[take:]
        if shutil.disk_usage(JOB).free<820*1024**2 or shutil.disk_usage(HERE).free<230*1024**2:
            raise RuntimeError('low local disk space')
        counts={s:sum(read(k)['level']==s for k in PLAN.glob('*.json'))+
             sum(q['level']==s and not (PLAN/(q['name']+'.json')).exists() for q in pending) for s in ('L','H')}
        assert counts['L']<=70 and counts['H']<=3,counts
        with futures.ThreadPoolExecutor(max_workers=take) as pool:
            tasks={pool.submit(execute,x):x['name'] for x in pending}
            while tasks:
                note('solving',cases=list(tasks.values()),active=[n for n in tasks.values() if batch.running(JOB/n)],
                       after_pair=len(group),counts=counts)
                done,_=futures.wait(tasks,timeout=90,return_when=futures.FIRST_COMPLETED)
                for item in done:
                    name=tasks.pop(item)
                    try:
                        r=item.result()
                        if r['solved']:checkpoint(name)
                        print('completed',name,r['solved'],r['fail'],flush=True)
                    except Exception as ex:
                        traceback.print_exc()
                        put(TMP/(name+'_error.json'),dict(at=stamp(),case=name,error=str(ex)[:300]))
                        # A failed candidate cannot be silently counted as measured.
                        if not (MET/(name+'.json')).exists():raise
def reduce_if_needed(j,b,g,f):
    # Up to one smaller pair per branch per round when the joint model cannot be used.
    ids=common(f,b)[1]
    if len(ids)>=2:return g,f
    choices=[u for u in g['pairs'] if u['label'] not in ids]
    if not choices:return g,f
    key={'A':0,'B':1,'C':4}[b]
    def useful(x):
        y=f['measured'].get(x['label'])
        return abs(y['odd'][key]) if y else -1
    chosen=max(choices,key=useful)
    direction=unit(np.array(chosen['offset'])/SCALE)
    small=memo(f'{j}{b}_retest',lambda:probes(f'Z{j}{b}',g['parent'],[direction],.50*g['radius']))
    watch(items(small))
    # Each direction may occur only once in a model.
    if not small['pairs']:return g,f
    updated=dict(g,pairs=[v for v in g['pairs'] if v['label']!=chosen['label']]+small['pairs'])
    f2=model(updated)
    if len(common(f2,b)[1])>=len(ids):return updated,f2
    return g,f
def shared():
    initial=memo('00_probes',lambda:probes('G','LC',np.eye(D),R0))
    assert len(initial['pairs'])==D
    return initial
def prep():
    base_check()
    g=shared()
    # Build both inputs and verify native tables before occupying the first two slots.
    for x in items(g)[:2]:prepare(x)
    for row in g['pairs']:
        print(row['label'],[round(row[k]['geometry']['step']['rms_um'],3) for k in ('plus','minus')],flush=True)
def run():
    note('initializing')
    prep()
    while not (OLD/'metrics/HC.json').exists() or not (OLD/'support/HC.json').exists():
        if (OLD/'metrics/HC.json').exists() and not get('HC')['solved']:raise RuntimeError('HC unsolved')
        note('awaiting_HC');time.sleep(30)
    for n in REF:checkpoint(n)
    lock=memo('baseline',lambda:dict(source={n:dict(solved=solved(n),physical=physical(n),nominal=qualifies(n),
              response=response(n),keys=KEYS,trace=get(n)['trace_sha'],rig=RIG,pose=POSE,hashes=spec(n)['spec']['hashes']) for n in REF},
              rounds=ROUNDS,forward_fraction_C=.90,shape_axes=LABELS,scales=SCALE))
    for n in REF:assert lock['source'][n]['trace']==get(n)['trace_sha']
    parents={b:'LC' for b in BR};direction={};radii={};accepted={b:[] for b in BR}
    watch(items(shared()))
    snapshot('shared')
    for j in range(1,ROUNDS+1):
        groups={}
        for b in BR:
            groups[b]=shared() if j==1 else memo(f'{j}{b}_pairs',
              lambda:probes(f'G{j}{b}',parents[b],direction[b],radii[b]))
        if j>1:watch([x for b in BR for x in items(groups[b])])
        models={};props={}
        for b in BR:
            p=parents[b];g=groups[b]
            assert g['parent']==p
            f=model(g)
            g,f=reduce_if_needed(j,b,g,f)
            groups[b]=g
            packet=memo(f'{j}{b}_fit',lambda:dict(group=g,fit=f))
            assert packet['fit']['parent']==p
            f=models[b]=packet['fit'];groups[b]=packet['group']
            props[b]=memo(f'{j}{b}_updates',lambda:propose(f'T{j}{b}',p,b,groups[b],f))
        watch([r['input'] for b in BR for r in props[b]])
        for b in BR:
            r=memo(f'{j}{b}_decision',lambda:choose(parents[b],b,groups[b],props[b]))
            assert r['parent']==parents[b]
            parents[b]=r['selected']
            if r['accepted']:accepted[b].append(parents[b])
            direction[b]=directions(b,models[b],r);radii[b]=r['next_radius']
            name=parents[b]
            a,_=shape(coords(name));pack(B/'design'/f'{b}{j}.npz',a=a)
            put(B/'design'/f'{b}{j}.json',dict(source=name,accepted=r['accepted'],pose=POSE,rig=RIG,
                   shape=coords(name),hashes=list(map(hasharray,a))))
        put(DATA/f'round{j}.json',dict(parents=parents,accepted=accepted))
        snapshot('round'+str(j))
    endpoints={};dispatched={}
    for b,n in parents.items():
        if n=='LC':endpoints[b]='HC';continue
        slug0=slug(coords(n))
        if slug0 in dispatched:endpoints[b]=dispatched[slug0];continue
        label='V'+b;dispatched[slug0]=label;endpoints[b]=label
        watch([plan(label,coords(n),'validate_'+b,'H')])
        put(DATA/'endpoints.json',dict(low=parents,high=endpoints))
        snapshot('validate'+b)
    put(DATA/'endpoints.json',dict(low=parents,high=endpoints))
    good=snapshot('final')
    note('finished' if good else 'finished_delivery_pending',accepted=accepted,high=endpoints)
if __name__=='__main__':
    assert __debug__
    with (TMP/'run.lock').open('a+b') as handle:
        handle.seek(0);msvcrt.locking(handle.fileno(),msvcrt.LK_NBLCK,1)
        try:
            if sys.argv[1:]==['--prepare']:prep()
            else:run()
        except Exception as exc:
            traceback.print_exc();note('needs_inspection',error=repr(exc)[:260]);raise
