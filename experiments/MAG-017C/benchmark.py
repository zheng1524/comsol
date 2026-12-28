"""One new process per measurement. Compare only accepted independent B1 solves."""
from update import *
from gate import stop_text
from machine import topology
GROUPS=OUT/'groups'
CHECKS=OUT/'qc'
def records(path):return sorted([read(p) for p in path.glob('*.json')],key=lambda r:r.get('epoch',0))
def batches():return records(GROUPS)
def run_qc(label):return read(CHECKS/(label+'.json'))
def valid(r):return (CHECKS/(r['label']+'.json')).exists() and run_qc(r['label'])['ok']
def stopped(b):return gates.info(b)['status']=='STOPPED'
def write_event(where,**extra):put(LOC/'status.json',dict(at=now(),stage=where,**extra))
def single_times():
    out={}
    for q in batches():
        if q['kind']=='forward' and q['ok'] and q['count']==1 and not stopped(q['branch']):
            out.setdefault(q['cores'][0],[]).append(q['elapsed'])
    return out
def fastest():
    data=single_times()
    if not data:raise Halt('no qualified baseline')
    return min(data,key=lambda k:np.median(data[k]))
def timing(records_):
    # Compilation, barrier, solver, export and audit. Ignore time between independent invocations.
    first=min(r['epoch'] for r in records_)
    last=max(run_qc(r['label'])['checked_epoch'] for r in records_)
    return first,last,last-first
def overlap(rs):
    if len(rs)==1:return dict(ok=True,overlap_s=0,concurrent_samples=0)
    if any('solve_start' not in r or 'solve_end' not in r or not (OUT/'usage'/(r['label']+'.npz')).exists() for r in rs):
        return dict(ok=False,overlap_s=0,concurrent_samples=0)
    # Require each process tree to be accumulating CPU time with advancing solver steps in the same intervals.
    left=max(r['solve_start'] for r in rs);right=min(r['solve_end'] for r in rs)
    grid=np.arange(left+6,right-6,6)
    both=np.ones(len(grid),bool)
    for r in rs:
        a=load(OUT/'usage'/(r['label']+'.npz'))['samples']
        i=np.searchsorted(a[:,0],grid-4).clip(0,len(a)-1)
        j=np.searchsorted(a[:,0],grid+4).clip(0,len(a)-1)
        both&=(a[j,1]-a[i,1]>1)&(a[i,4]>0)&(a[j,4]>a[i,4])&(a[i,3]>0)
    span=max(0,right-left)
    launch_span=np.ptp([r['batch_epoch'] for r in rs])
    return dict(ok=bool(launch_span<5 and span>30 and both.sum()>=3),overlap_s=span,
                launch_span_s=launch_span,concurrent_samples=int(both.sum()))
def repeat_gradient(r,prev):
    a,b=[load(LOC/'adjoint'/(v['label']+'.npz')) for v in (r,prev)]
    rel={}
    for k in ['table','angle','direct','probe']:
        err=np.linalg.norm(a[k]-b[k]);scale=np.linalg.norm(b[k])
        assert err<max(1e-8,scale*1.e-5),k
        rel[k]=err/max(1.e-8,scale)
    return rel
def check_run(r):
    lab=r['label'];path=CHECKS/(lab+'.json')
    if path.exists():
        q=read(path);assert q['code']==r['code']
        return q
    issue=r.get('issue','')
    q=dict(label=lab,code=r.get('code'),ok=False)
    try:
        if not issue:
            assert r['state']=='solved' and r['trace']['cores']==[r['np']] and r['trace']['uniform']
            assert filehash(WORK/lab/'batch.log')==r['log_hash']
            a=audit(lab) if (AUD/(lab+'.json')).exists() else analyze(r)
            assert a['key']==r['key'] and a['code']==r['code']
            q.update(valid=a['valid'],motion=a['ok'],D6=a.get('D6'),S6=a.get('S6'))
            if not a['valid']:issue='numerics'
            if not issue and r['name']=='B1':
                if not a['ok']:issue='motion'
                ref='F2XA' if group_record('F2X') and group_record('F2X')['ok'] else 'F2A'
                first=r['branch']=='F2' and r['group'] in ('F2','F2X')
                if first:
                    x0=load(ROOT.parent/'MAG-017B/study/evidence/B1v.npz')['cm']
                    b=read(OUT/'offline.json');ref='offline_017B'
                else:
                    b=audit(ref);x0=evidence(ref)['cm']
                    main=rec(ref)
                    assert all(r[k]==main[k] for k in ['key','settings','mesh','M','table'])
                n=r['frames']
                q.update(reference=ref,cm_max_mm=abs(evidence(lab)['cm']-x0[:n]).max())
                if n==321:q.update(D6_error=abs(a['D6']-b['D6']))
                if q['cm_max_mm']>=.005 or q.get('D6_error',0)>=.001:issue='trajectory'
                if r['mode']=='adjoint':
                    assert r['measure']['history_norm']>0 and r['measure']['contact_norm']>0
                    for o in records(TRIAL):
                        if o['label']!=lab and o['mode']=='adjoint' and o['end']==r['end'] and valid(o):
                            q.update(gradient_relative=repeat_gradient(r,o),gradient_reference=o['label'])
                if r['mode']=='forward' and not first and r['maxiter']==main['maxiter']:assert r['code']==main['code']
            if not issue and r['name']=='B2s' and not a['ok']:issue='motion'
    except Exception as ex:
        (WORK/lab/'qc_error.log').write_text(traceback.format_exc(),encoding='utf8')
        issue='consistency_'+type(ex).__name__
    q.update(ok=not issue,issue=issue,checked=now(),checked_epoch=time.time())
    if lab=='F2A' and (AUD/'F2A.json').exists():
        # Supervised baseline was audited before controller attachment.
        q.update(checked_epoch=(AUD/'F2A.json').stat().st_mtime,checked=audit(lab)['checked'])
    put(path,q)
    if issue and not stopped(r['branch']):
        gates.freeze(r['branch'],lab,issue,log_hash=r.get('log_hash'),step=(r.get('trace') or {}).get('last'))
    log('checked',lab,q['ok'],issue)
    return q

def summarize(group,kind,rs):
    qs=[run_qc(r['label']) for r in rs]
    t0,t1,elapsed=timing(rs);cross=overlap(rs)
    ok=all(q['ok'] for q in qs) and cross['ok']
    branch=rs[0]['branch'];issues=[q['issue'] for q in qs if not q['ok']]
    if not issues and not cross['ok'] and not stopped(branch):
        gates.freeze(branch,group,'no_overlap');issues=['no_overlap']
    q=dict(group=group,kind=kind,branch=branch,labels=[r['label'] for r in rs],cores=[r['np'] for r in rs],
           epoch=t0,end=t1,elapsed=elapsed,count=len(rs),valid=sum(int(q['ok']) for q in qs),ok=ok,checks=cross,issues=issues)
    q.update(rate=3600*q['valid']/elapsed)
    put(GROUPS/(group+'.json'),q)
    return read(GROUPS/(group+'.json'))

def group_record(g):
    path=GROUPS/(g+'.json')
    return read(path) if path.exists() else None

def series(branch,group,kind,specs,checkpoint,reserve=0):
    """One attempt, plus a single targeted Newton repair only for retiming. A stopped branch cannot relaunch."""
    if stopped(branch):return None
    for retry in [False,True]:
        name=group+('X' if retry else '')
        got=group_record(name)
        if not got:
            def on_result(r):
                q=check_run(r)
                if q['ok'] or stopped(branch):return
                if retry or gates.info(branch)['used'] or q['issue']!='retiming':
                    gates.stop(branch,'复验仍失败' if retry else '无可确认的针对性修正，隔离该分支',
                               affected=r['label'],issues=[q['issue']])
                    checkpoint('stopped-'+r['label'])
                else:
                    checkpoint('frozen-'+r['label'])
            if retry and gates.info(branch)['status']=='FROZEN':
                gates.amend(branch,'保持 1 ms、容差与物理不变。仅将牛顿上限 48 调至 80，阻尼下限设为 1e-7。')
            if not (branch=='F2' and not retry and runfile('F2A').exists() and gates.info(branch)['status']=='FROZEN'):
                gates.guard(branch,retry)
            jobs=[(name+chr(65+i),design,k,mode,end,branch,name,retry,'newton' if retry else '') for i,(design,k,mode,end) in enumerate(specs)]
            seen=[j for j in jobs if runfile(j[0]).exists()]
            if seen:
                if len(seen)!=len(jobs) or any(rec(j[0])['state']=='reserved' for j in seen):raise Halt('unfinished group '+name)
                rs=[rec(j[0]) for j in jobs]
                for r in rs:on_result(r)
            else:
                snap=resources(1)
                put(OUT/'resources'/(name+'.json'),snap)
                if snap['disk_work_gib']<2.5 or snap['disk_system_gib']<1:raise Budget('disk')
                if snap['free_gib']<.65 or snap['other_solvers']>0:raise Budget('external load')
                write_event(name,labels=[j[0] for j in jobs])
                rs=group_run(jobs,on_result)
            got=summarize(name,kind,sorted(rs,key=lambda r:r['label']))
        if stopped(branch):return None
        if got['ok']:
            if retry and gates.info(branch)['status']=='RETEST':gates.restored(branch,name)
            return got
        # The full batch is the minimum test for a claim about simultaneous solves.
        correction=(not retry and not gates.info(branch)['used'] and set(got['issues'])=={'retiming'}
                    and remain()>max(120,got['elapsed']*.9)+reserve and len(ledger()['items'])+len(specs)<=P['max_launches'])
        if correction:continue
        gates.stop(branch,'复验仍失败' if retry else '无有据且预算内的修正',affected=got['labels'],issues=got['issues'])
        checkpoint('stopped-'+name)
        return None

def skip(name,reason):
    f=OUT/'skipped'/(name+'.json')
    if not f.exists():
        put(f,dict(group=name,at=now(),why=reason,remaining=remain(),starts=len(ledger()['items'])))
        log('skip',name,reason)
def skipped(name):return (OUT/'skipped'/(name+'.json')).exists()
def resource_ok(name,cores,adjoint=False):
    snap=resources(.5);top=topology()
    mem=max([r.get('peak_mib',0)/1024 for r in records(TRIAL) if r['mode']=='forward']+[.82])
    need=.48+len(cores)*(mem+(.32 if adjoint else .0))
    put(OUT/'resources'/(name+'Plan.json'),dict(**snap,need_gib=need,cores=cores,available=top['available_cores']))
    return len(cores)<=P['parallel'] and sum(cores)<=min(P['physical'],top['available_cores']) and snap['free_gib']>=need
