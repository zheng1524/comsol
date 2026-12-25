"""Single writer per study, thread-safe cost reservations. An interrupted job keeps its debit."""
from common import *
import threading,contextlib
L=OUT/'budget.json'
PROTOCOL=read(ROOT/'protocol.json')
lock=threading.RLock()
def ledger():
    return read(L) if L.exists() else dict(F=0,R=0,COMSOL=0,items=[],start=now())
def settle(b):
    for k in ('F','R','COMSOL'):
        b[k]=round(sum(r['charged'] for r in b['items'] if r['kind']==k),9)
    b['timestamp']=now();put(L,b)
def fingerprint(files):
    return digest([S,*[(ROOT/(s+'.py')).read_text(encoding='utf8') for s in files.split()]])
physics=fingerprint('common geometry solid material mechanics')
@contextlib.contextmanager
def exclusive():
    import msvcrt
    with (LOC/'worker.lock').open('a+b') as f:
        f.seek(0)
        try:msvcrt.locking(f.fileno(),msvcrt.LK_NBLCK,1)
        except OSError:raise RuntimeError('MAG-014 already running')
        b=ledger()
        for r in b['items']:
            if r['state']=='reserved':
                r.update(state='interrupted',finish=now())
                p=LOC/(r['label']+'_part.npz')
                if r['kind'] in ('F','R') and p.exists():
                    with np.load(p) as saved:
                        n=int(saved['steps'])-r.get('prefix_steps',0)
                    if n>0:r['charged']=min(r['reserve'],(n+5000)/40000)
        settle(b)
        local=LOC/'process.json'
        put(local,dict(pid=os.getpid(),start=now(),phase=sys.argv[1:]))
        try:yield
        finally:
            put(local,dict(pid=os.getpid(),exit=now(),phase=sys.argv[1:]))
            f.seek(0);msvcrt.locking(f.fileno(),msvcrt.LK_UNLCK,1)

@contextlib.contextmanager
def charge(tag,kind,steps=40000,**meta):
    unit=steps/40000 if kind in ('F','R') else 1
    with lock:
        b=ledger()
        group='A' if kind=='COMSOL' else ('D' if tag.startswith('D_') else 'B')
        spent=sum(r['charged'] for r in b['items'] if r['group']==group and r['kind']==kind)
        if b[kind]+unit>PROTOCOL['max_cost'][kind]+1.e-10 or spent+unit>PROTOCOL['allocation'][group][kind]+1.e-10:raise RuntimeError('budget exhausted '+tag)
        if any(r['kind']==kind and r['label']==tag and r['state'] in ('reserved','done') for r in b['items']):raise RuntimeError('already charged '+tag)
        assert sum(e['state']=='reserved' for e in b['items'])<2
        i=len(b['items'])
        row=dict(id=i,label=tag,group=group,physics=physics,kind=kind,cells=1536 if kind in ('F','R') else 0,steps=steps,reserve=unit,charged=unit,
                 pid=os.getpid(),start=now(),state='reserved',**meta)
        b['items'].append(row);settle(b)
    t=time.perf_counter()
    if kind!='P':log('reserve',i,tag,kind,unit)
    try:
        yield row
        row.update(state='done',exit_code=0)
    except BaseException as exc:
        row.update(state='failure',exit_code=1,error=repr(exc)[:300])
        raise
    finally:
        row.update(seconds=time.perf_counter()-t,finish=now())
        if 'actual_steps' in row and kind in ('F','R'):row['charged']=row['actual_steps']/40000
        with lock:
            b=ledger();b['items'][i]=row;settle(b)
        if kind!='P':log(row['state'],tag,round(row['seconds'],2),'s',b['F'],b['R'])
