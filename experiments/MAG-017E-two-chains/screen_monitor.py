"""Follow the original 017D slots in order, one solver. Resume only after checking originals.
No reset, retry, hold clearance, recheck, isolation, or eligibility changes.
"""
from paths_e import *
from gate_e import verify_screen
from screen_batch import LOCAL, CODES, next_case, ROSTER
from summarize import report
import subprocess as sp, shutil, psutil, traceback
from contextlib import contextmanager
P=L/'screen'
@contextmanager
def exclusive(path):
    import msvcrt
    path.parent.mkdir(parents=True,exist_ok=True)
    with path.open('a+b') as f:
        f.seek(0)
        msvcrt.locking(f.fileno(),msvcrt.LK_NBLCK,1)
        try:yield
        finally:
            f.seek(0)
            msvcrt.locking(f.fileno(),msvcrt.LK_UNLCK,1)
def announce(*msg):print(now(),*msg,flush=True)
def monitor(c):
    return LOCAL/'monitor'/c/'progress.json'
def sample(c):
    return load_json(monitor(c))
def active():
    return any((p.info['name'] or '').lower().startswith('comsolbatch') for p in psutil.process_iter(['name']))
def start(c):
    assert c!='B0' and not (R/c).exists() and not monitor(c).parent.exists()
    assert next_case(LOCAL)==c and not active()
    check_core()
    assert shutil.disk_usage(LOCAL).free>4*2**30
    assert psutil.virtual_memory().available>1.2*2**30
    assert len(psutil.Process().cpu_affinity())>=8
    announce('Dispatch after predecessor audit',c)
    with (LOCAL/(c+'.out')).open('xb') as f,(LOCAL/(c+'.err')).open('xb') as g:
        worker=sp.Popen([sys.executable,'-u','-B','observe.py',c],cwd=D,stdout=f,stderr=g,creationflags=sp.CREATE_NO_WINDOW)
    for _ in range(60):
        if monitor(c).is_file():return worker
        assert worker.poll() is None,'inspect preflight of '+c
        time.sleep(1.)
    raise RuntimeError('observer start unconfirmed')
def progress(c,stage,**kw):
    dump(P/'live.json',dict(at=now(),code=c,stage=stage,pid=os.getpid(),**kw))
def watch(c):
    seen=False;last=-1
    while True:
        s=sample(c)
        u=int(s.get('step',0))
        alert=s.get('alert')
        if alert and not seen:announce('Alert; preserve current solve; no dispatch',c,alert);seen=True
        if s.get('finished'):
            announce('Returned',c,s['stage'],s['exit_code'],u)
            return s
        assert psutil.pid_exists(s['controller']) and time.time()-monitor(c).stat().st_mtime<150,'stale monitor '+c
        if u//100>last:
            last=u//100;announce(c,u,s.get('ms'),s.get('cores'),round(s['elapsed_s']))
        progress(c,s.get('stage'),step=u,ms=s.get('ms'),elapsed=s.get('elapsed_s'),cores=s.get('cores'),
                 alert=alert,remaining_s=round(s['estimate_to_1200_s']) if s.get('estimate_to_1200_s') else None)
        time.sleep(8)
def graphics(c):
    with (P/(c+'_figures.txt')).open('ab') as f:
        return sp.Popen([sys.executable,'-B','-u',str(E/'screen_figures.py'),c],cwd=E,stdout=f,stderr=sp.STDOUT,
                        creationflags=sp.CREATE_NO_WINDOW|sp.BELOW_NORMAL_PRIORITY_CLASS)
def drive():
    check_core()
    fig=None
    seen={}
    run=None
    for c in CODES:
        path=R/c
        progress(c,'review')
        if not monitor(c).exists():
            assert not path.exists(),'unmonitored launch: inspect existing slot'
            run=start(c)
        if not sample(c).get('finished'):watch(c)
        if run is not None:run.wait(timeout=60);run=None
        state=load_json(path/'status.json')
        if state['state']=='STOPPED' and (path/'isolated.json').exists():
            assert load_json(path/'isolated.json')['log_sha']==sha_file(path/'batch.log')
            announce('Already isolated',c)
            continue
        assert state['state']=='AUDITED', 'preserve failed slot '+c
        r=verify_screen(c)
        prior=[v['wall_s'] for v in seen.values()]
        seen[c]=r
        remaining=len(CODES)-len(seen)
        mean=np.mean(prior+[r['wall_s']])
        rec=dict(accepted=now(),code=c,route=r['route'],sha=r['log_sha'],total_audited=len(seen),
                 remaining_estimate_s=round(mean*remaining),steps=r['steps'])
        if not (P/(c+'.json')).exists():dump(P/(c+'.json'),rec,True)
        if r['route']=='HOLD' and not (path/'hold_review.json').is_file():
            raise RuntimeError('HOLD '+c+' requires local evidence review')
        later=CODES[CODES.index(c)+1:]
        if not any((R/k).exists() or monitor(k).exists() for k in later):
            assert next_case(LOCAL)==(later[0] if later else None)
        else:
            assert (R/later[0]).exists() or monitor(later[0]).exists()
        announce('Independent screen gate passed',c,'estimated remaining seconds',rec['remaining_estimate_s'])
        if fig is not None and fig.poll() is not None:
            if fig.returncode:announce('Supplement pending; no effect on acceptance',fig.returncode)
            fig=None
        if not (SCREEN/'signals'/(c+'_audit.json')).exists():
            if fig is None:fig=graphics(c)
            else:announce('Defer nonblocking plot',c)
    assert next_case(LOCAL) is None
    progress('H0','SCREEN_AUDITED',audited=list(seen))
    announce('Screen slots closed; independent chain selection may start')
    if fig is not None:fig.wait()
    report(R,SCREEN)
    announce('Finished')
if __name__=='__main__':
    with exclusive(P/'guard'):
        try:drive()
        except BaseException as exc:
            rec=load_json(P/'live.json') if (P/'live.json').exists() else {}
            progress(rec.get('code','-'),'INSPECT',last=rec.get('stage'),error=str(exc)[:220])
            traceback.print_exc();raise
