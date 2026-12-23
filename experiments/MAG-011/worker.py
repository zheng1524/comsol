"""Independent Windows worker. Preflight, publish, bounded continuation, final audit and readback."""
from report import make
from trajectory import *
from panels import series
from verify import check
from publish import guard,publish,git,BRANCH
import re,traceback
JOB=LOC/'worker.json'
def audit():
    check()
    for name in ('README.md','METHOD.md','STATUS.md','REPRODUCE.md'):
        for dest in re.findall(r'\]\(([^)]+)\)',(ROOT/name).read_text(encoding='utf8')):
            if not dest.startswith(('https://','#')):
                assert (ROOT/dest.split('#')[0]).exists(),(name,dest)
    assert not any(r['state']=='reserved' for r in ledger()['items'])
    log('relative links / settled ledger OK')

def execute(send):
    guard()
    reconcile()
    job=dict(pid=os.getpid(),input=git('rev-parse','HEAD'),started=now())
    def mark(state,**kwargs):
        job.update(state=state,updated=now(),**kwargs)
        put(JOB,job);log('worker',state,job['pid'])
    try:
        last=read(OUT/'status.json') if (OUT/'status.json').exists() else {}
        if last.get('phase')=='final':
            audit()
            if send:mark('complete',sha=publish())
            return
        assert read(OUT/'direction_local.json')['passed'] and result('K3_033_diag')['valid']
        if len(notes())==1 and not (OUT/'plans'/'K3_033_r2b.json').exists():
            mark('front')
            make('front',job.copy())
            audit()
            if send:mark('verified_front',sha=publish())
        else:
            assert (OUT/'status.json').exists() and last['phase']=='front'
        mark('rounds')
        reason=last_rounds()
        mark('control',rounds=reason)
        if reason=='finished':controls()
        mark('plot')
        series('final')
        mark('verify')
        make('final',job.copy(),reason)
        audit()
        mark('publish')
        if send:mark('complete',sha=publish())
        else:mark('local')
    except BaseException as exc:
        mark('paused',error=str(exc)[:330])
        raise

if __name__=='__main__':
    with exclusive():
        if sys.argv[1:]==['publish']:execute(True)
        elif sys.argv[1:]==['local']:execute(False)
        else:guard();audit();log('dry verification only',best())
