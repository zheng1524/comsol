"""Restartable background phase. Serial coordinator, at most two solver jobs."""
from verify import *
import traceback,subprocess
def stage(label):
    log('stage',label)
    put(LOC/'status.json',dict(at=now(),pid=os.getpid(),stage=label,budget=[ledger()['F'],ledger()['R']]))
def publish(phase):
    if 'publish' not in sys.argv:return
    stage('publish '+phase)
    subprocess.run(['pwsh.exe','-NoProfile','-File',str(ROOT/'publish.ps1'),phase],cwd=ROOT,check=True)
def finish():
    from charts import chart_group,legacy
    from report import report
    stage('readback');deliver()
    stage('figures')
    legacy()
    for base in BASE:
        tags=[base]+[r['id'] for r in tests(base)]
        if best(base)!=base:tags.extend(x['id'] for x in tests(best(base)))
        chart_group(tags)
    stage('checks')
    put(OUT/'verified.json',audit_results(True))
    report()
    publish('final')
def front():
    stage('archive')
    if not (OUT/'frozen.json').exists():__import__('archive').audit()
    frozen();stage('baseline')
    for tag in BASE:fields(tag)
    pool2(observe,BASE)
    stage('four gradients')
    reverse(SOURCE,['D','lateral','tilt','weak'])
    stage('source FD and A');source()
    deliver()
    put(OUT/'verified.json',audit_results(False))
def resume():
    verified=read(OUT/'verified.json')
    assert verified['physics']==physics
    if verified['stage']=='final':
        audit_results(True);publish('final');return
    stage('controls')
    controls()
    stage('hypothesis')
    rule()
    stage('target and continuation')
    compare()
    finish()
if __name__=='__main__':
    try:
        with exclusive():
            arg=sys.argv[1]
            if arg=='repeat':front();resume()
            elif arg=='resume':resume()
            elif arg=='finalize':finish()
            else:raise ValueError(arg)
            stage('done')
    except BaseException:
        write(LOC/'failure-'+str(os.getpid())+'.txt',traceback.format_exc())
        raise
