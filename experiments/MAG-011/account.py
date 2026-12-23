"""Single budget across workers. An interruption leaves the outstanding reservation charged."""
from common import *
import threading,contextlib
LEDGER=BASE/'budget.json'
lock=threading.Lock()
def settle(b):
    for k in 'FR':
        b[k]=sum(r['charged'] for r in b['items'] if r['kind']==k)
        assert b[k]<=S['max_'+k]+1.e-10
    b['timestamp']=now();put(LEDGER,b)
def ledger():
    return read(LEDGER) if LEDGER.exists() else dict(F=0,R=0,items=[],limits=[30,10])
@contextlib.contextmanager
def charge(tag,kind,steps,level='nominal'):
    cells=int(np.prod(S[level]))
    unit=cells/(1536*40000)
    with lock:
        b=ledger()
        if b[kind]+steps*unit>S['max_'+kind]+1.e-10:raise RuntimeError('budget exhausted '+tag)
        idx=len(b['items'])
        r=dict(id=idx,label=tag,kind=kind,wall_k=S['wall_k'],implicit=not EXPLICIT,cells=cells,steps=steps,reserve=steps*unit,charged=steps*unit,
               pid=os.getpid(),start=now(),state='reserved')
        b['items'].append(r);settle(b)
    t=time.perf_counter()
    log('reserve',idx,kind,tag,round(steps*unit,5))
    try:
        yield r
        r['state']='done'
    except BaseException as exc:
        r.update(state='failure',error=repr(exc)[:320])
        if isinstance(exc,ArithmeticError) and isinstance(exc.args[0],tuple):
            r['actual_steps']=int(exc.args[0][2])+1-int(r.get('prefix_steps',0))
        raise
    finally:
        r['seconds']=time.perf_counter()-t
        if 'actual_steps' in r:r['charged']=max(0,min(steps,r['actual_steps']))*unit
        r['finish']=now()
        with lock:
            b=ledger();b['items'][idx]=r;settle(b)
        log(r['state'],idx,tag,round(r['seconds'],2),'s',b['F'],b['R'])
