"""Wait for two terminal studies, lock the predictions, check at most two pairs, then publish."""
from concurrent.futures import ThreadPoolExecutor
from update import *
import shutil
def publish(phase):
    pwsh=shutil.which('pwsh.exe') or shutil.which('powershell.exe')
    for attempt in range(3):
        with (LOC/('publish-'+phase+'.log')).open('ab') as f:
            try:
                p=subprocess.run([pwsh,'-NoProfile','-File',str(ROOT/'publish.ps1'),phase],cwd=ROOT,stdout=f,stderr=subprocess.STDOUT,
                    creationflags=subprocess.CREATE_NO_WINDOW,timeout=480)
                if p.returncode==0:
                    path=LOC/('verified-'+phase+'.json')
                    return json.loads(path.read_text(encoding='utf-8-sig'))['sha']
            except Exception:traceback.print_exc()
        time.sleep(7+attempt*10)
    return None

def qualifies(tag):
    r=rec(tag)
    if r['state']!='solved':return False
    q=analyze(r)
    return q['ok']

def render(phase):
    from report import report
    from verify import verify
    from figures import surfaces_chart,motion,FIG
    issue=[]
    if (OUT/'prediction.json').exists():
        proof=read(OUT/'prediction.json')
        if not (FIG/'surfaces.png').exists():surfaces_chart(proof)
    labels=[('T8','S00'),('shell_plus','外壳 +'),('shell_minus','外壳 −'),('cores_plus','双芯 +'),('cores_minus','双芯 −'),('joint_plus','联合 +'),('joint_minus','联合 −')]
    rows=[(t,v) for t,v in labels if (AUD/(t+'.json')).exists()]
    if rows:motion(rows)
    report(phase);verify(deep=phase!='front')

def validate(proof):
    from verify import verify
    if proof['budget']['choice']=='predictions_only':return '余时不足以覆盖一对独立正算，止于冻结预测。'
    for pair in proof['pairs']:
        names=[row['name'] for row in pair['arms']]
        completed=all((TRIAL/(t+'.json')).exists() for t in names)
        if not completed:
            already=[q['seconds'] for q in ledger()['items'] if q['name']!='S00' and q['state']=='solved']
            estimate=max(already) if already else (proof['budget']['estimate_s']-70)/1.08
            if remain()<estimate+72:return '余时不足以启动下一对，已停止。'
        status('forward',labels=names)
        assert proof==read(OUT/'prediction.json') and proof['protocol']==filehash(ROOT/'protocol.json')
        for row in pair['arms']:
            name=row['name']
            assert sha(mesh(name)['tb'])==row['table'] and restore(name)[2]['key']==row['key']
            assert filehash(OUT/'design'/(name+'.npz'))==row['design_hash']
        def run(label):return solve(label,label,.96,'mixed-forward',P['dt_s'])
        with ThreadPoolExecutor(2) as pool:
            records=list(pool.map(run,names))
        for r in records:
            if r['state']=='solved':analyze(r)
        check=compare(pair,proof['history'])
        log(pair['name'],check)
        verify(False)
    return ''

def close():
    reason='';predsha=None;failure=None
    try:
        status('audit_terminals')
        for k in ('T4','T8'):recover_timing(k)
        ok=[qualifies(t) for t in ('T4','T8')]
        if not all(ok):
            reason='终端求解或稳定性检查未通过。详见 '+ '、'.join(t for t,q in zip(['T4','T8'],ok) if not q)+' 的运行记录。'
        else:
            status('shape_and_freeze')
            proof=predict()
            render('prediction')
            status('prediction_frozen',digest=filehash(OUT/'prediction.json'))
            # The atomic local freeze must precede any validation. A network failure cannot change the direction.
            predsha=publish('prediction')
            reason=validate(proof)
    except Exception as ex:
        traceback.print_exc()
        failure=type(ex).__name__
        reason='流程中止于 '+read(LOC/'status.json')['state']+'（'+failure+'），仅保留已完成证据。'
    put(OUT/'end.json',dict(at=now(),reason=reason,problem=failure,prediction_sha=predsha,remaining=remain()))
    status('checking_final',problem=failure)
    render('final')
    status('publishing')
    sha=publish('final')
    status('complete' if sha else 'publish_failed',sha=sha,problem=failure,reason=reason)
    if not sha:raise RuntimeError('check local publish-final.log')

def wait_for_terminals():
    while True:
        b=ledger()
        pair={k:rec(k)['state'] for k in ('T4','T8')}
        if 'reserved' not in pair.values() and not any(e['state']=='reserved' for e in b['items']):break
        if remain()<-90:raise Budget('unsettled reservation')
        time.sleep(25)
    for i in range(15):
        if read(LOC/'owner.json').get('exit'):return
        time.sleep(2)

if __name__=='__main__':
    if sys.argv[1]=='watch':
        lock=(LOC/'watch.lock').open('a+b')
        lock.seek(0);msvcrt.locking(lock.fileno(),msvcrt.LK_NBLCK,1)
        put(LOC/'watch.json',dict(pid=os.getpid(),start=now()))
        wait_for_terminals()
    elif sys.argv[1]!='finish':raise ValueError('watch or finish')
    with exclusive():close()
