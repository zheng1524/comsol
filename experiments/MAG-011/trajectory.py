"""Finite remaining schedule. Trial files are idempotent and the budget is always reserved first."""
from propose import *
from restart import register
import contextlib,subprocess
from account import settle
@contextlib.contextmanager
def exclusive():
    with (LOC/'runner.lock').open('a+b') as guard:
        if os.name=='nt':
            import msvcrt
            guard.seek(0)
            msvcrt.locking(guard.fileno(),msvcrt.LK_NBLCK,1)
        else:
            import fcntl
            fcntl.flock(guard,fcntl.LOCK_EX|fcntl.LOCK_NB)
        yield

def reconcile():
    b=ledger();changed=False
    for i in b['items']:
        if i['state']!='reserved':continue
        pid=int(i['pid'])
        if os.name=='nt':
            state=subprocess.check_output(['tasklist','/FI',f'PID eq {pid}','/FO','CSV','/NH'])
            if ('"'+str(pid)+'"').encode() in state:raise RuntimeError(f'worker {pid} still active')
        else:
            try:os.kill(pid,0)
            except ProcessLookupError:pass
            else:raise RuntimeError(f'worker {pid} still active')
        i.update(state='stopped_charged_full',finish=now(),note='Interrupted worker absent, retained full reservation')
        changed=True
    if changed:settle(b)

def available(units):return ledger()['F']+units<=S['max_F']+1.e-9
def first_local():
    assert read(OUT/'direction.json')['passed']
    base=register()['tag']
    p=plan(base,'K3_033_r2',2)
    if p['feasible']:
        def local_check():
            local=p['local_open']
            a=audit_direction(p,'_local',local_only=local)
            if not a['passed'] and available(4):a=audit_direction(p,'_local_small',.1,local_only=local)
            if not a['passed']:raise RuntimeError('derivative audit failed, pause shared update path')
        # Only the independent forward evaluation may overlap the two audit solves.
        # No acceptance can be recorded before the derivative audit passes.
        if not (OUT/'decisions'/(p['tag']+'.json')).exists():
            def dispatch(i):
                if i:return local_check()
                return run(p['tag'],design(p['tag']))
            parallel(dispatch,[0,1],2)
    return evaluate(p)

def notes():
    return [read(p) for p in sorted((OUT/'decisions').glob('K3_033_r*.json'))]
def best():
    t=register()['tag']
    for r in notes():
        assert r['base']==t
        if r['accepted']:t=r['tag']
    return t

def last_rounds():
    first_local()
    t=register()['tag']
    scale=1.
    for i in (2,3):
        tag='K3_033_r'+str(i)
        p=plan(t,tag,i,scale)
        a=evaluate(p)
        if a['accepted']:
            t=tag;scale=1.;continue
        if not p['feasible']:return 'stopped_geometry'
        btag=tag+'b'
        retry=(OUT/'decisions'/(btag+'.json')).exists()
        if retry or (available(1+(i==2)) and sum(r['tag'].endswith('b') for r in notes())<S['max_retry']):
            q=plan(t,btag,i,p['actual_scale']*.5)
            a=evaluate(q)
            if a['accepted']:
                t=btag;scale=1.;continue
            scale=q.get('actual_scale',p['actual_scale']*.5)*.5
        else:scale=p['actual_scale']*.5
    assert t==best()
    return 'finished'

def controls():
    # Fix the comparison once, including on a resumed run.
    path=OUT/'control_choice.json'
    if not path.exists():
        b=register()['tag'];t=best()
        if b!=t and available(2*3200/1536):choice='dense'
        elif available(2):choice='two_phase'
        else:choice='budget'
        put(path,dict(choice=choice,start=b,end=t,at=now()))
    z=read(path);choice=z['choice']
    if choice=='dense':
        def dense(t):return run(t+'_dense',design(t),8,level='dense')
        rows=parallel(dense,[z['start'],z['end']],2)
        put(OUT/'dense.json',rows)
    elif choice=='two_phase':
        def split(mode):
            p=plan('K2_017','K2_017_'+mode,1,mode=mode,previous='K2_017_diag')
            return evaluate(p)
        rows=parallel(split,['body','cores'],2)
        put(OUT/'split.json',rows)
    return choice

if __name__=='__main__':
    with exclusive():
        if 'wait' in sys.argv:
            for i in range(600):
                if not any(a['state']=='reserved' for a in ledger()['items']):break
                if i%30==0:log('waiting for previous gradient to settle')
                time.sleep(2)
        reconcile()
        if 'front' in sys.argv:log('first local decision',first_local())
        elif 'finish' in sys.argv:log(last_rounds(),controls())
        else:log('resume check only',best(),ledger()['F'],ledger()['R'])
