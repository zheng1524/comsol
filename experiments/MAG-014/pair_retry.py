"""A single paired retry. Same independently checked weak form and timestep on both members."""
from landing_gate import *
from worker import status, publish
from concurrent.futures import as_completed
NATIVE_LABEL='recheck'
def evaluate(tag,label,r):
    if r['state']!='done':return dict(**r,valid=False)
    proof=audit(label)
    a=load(LOC/(tag+'_gauss.npz'));q=load(LOC/label/'q.npz')
    x=q['cm'];support=q['ratio'];data=q['data'];u=np.rint(q['nm']*.001)
    pack(PAIR/(label+'.npz'),data=data,cm=x,ratio=support,u=u.astype('i2' if np.max(abs(u))<32760 else 'i4'),
         x0=a['x']*1000,e=a['e'])
    xx=x[160:,0];frac=data[160:320,8]/np.maximum(1.e-14,data[160:320,7])
    active=support[160:320]>.01
    sw=np.flatnonzero(np.diff((frac[active]>.5).astype(int)))+1
    phases=np.diff(xx[::10]).reshape(4,4).mean(0)
    return dict(**r,valid=proof['accepted'],checks=proof,D=(xx[-1]-xx[0])/4,cycles=np.diff(xx[::40]),phases=phases,
         support=support[160:320].mean(),switches=np.flatnonzero(active)[sw],peak_side_mm=max(abs(x[160:,2]-x[160,2])))
def validate():
    d=read(HERE/'gate.json');assert d['approved']
    for k,v in d['inputs'].items():assert v==filehash(ROOT/k)
    assert d['nominal_dt']==.001
    for tag,key in zip([SRC,A],SHORTS[-2:]):
        early=read(HERE/(key+'.json'));assert early['state']=='done' and early['tag']==tag and early['scheme']==d['scheme']
        assert early['input_file']==filehash(LOC/(tag+'_gauss.npz'))
        for end,ref in [(.09,early['source']),(.96,d['prepared'][tag])]:
            assert hashlib.sha256(template(tag,.001,end,d['scheme']).encode('ascii')).hexdigest()==ref
    b=ledger(); assert all(r['state']!='reserved' for r in b['items'])
    n=sum(not (HERE/(NATIVE_LABEL+'_'+t+'.json')).exists() for t in [SRC,A])
    assert b['COMSOL']+n<=4 and b['F']<=19 and b['R']<=10
    log('checked',d['scheme'],n,'new reservations required')
    return d
def run_one(tag,d):
    label=NATIVE_LABEL+'_'+tag
    p=PAIR/(label+'.json')
    if p.exists():return read(p)
    dest=HERE/p.name
    if not dest.exists():
        with charge(label,'COMSOL',steps=960,parent=tag,dt=.001,template_sha=d['prepared'][tag],scheme=d['scheme']) as debit:
            r=solve(tag,label,.96,.001,d['scheme'],True)
            debit['native_state']=r['state']
            if r['state']!='done':
                put(p,dict(**r,valid=False));raise RuntimeError('COMSOL failure '+label)
    r=read(dest);assert r['source']==d['prepared'][tag] and r['full']
    if r['state']=='running':raise RuntimeError('unfinished native process '+label)
    out=evaluate(tag,label,r);put(p,out);log(label,'D',out.get('D'),'valid',out['valid'])
    return read(p)
def run(sync):
    with exclusive():
        d=validate()
        status('A_retry',scheme=d['scheme'])
        errors={};rows={}
        with ThreadPoolExecutor(2) as pool:
            pending={pool.submit(run_one,t,d):t for t in [SRC,A]}
            for job in as_completed(pending):
                t=pending[job]
                try:rows[t]=job.result()
                except Exception as exc:
                    traceback.print_exc();errors[t]=repr(exc)[:200]
                status('A_retry',finished=list(rows),exceptions=errors)
        pair=comparison([rows[k] for k in [SRC,A] if k in rows])
        pair.update(at=now(),scheme=d['scheme'],dt=.001,errors=errors,gate=filehash(HERE/'gate.json'))
        p=PAIR/'decision.json';y=read(p);y[NATIVE_LABEL]=pair;put(p,y)
        log('paired',pair);status('A_report',results=pair)
        if sync:
            try:
                from landing_report import deliver
                deliver()
                sha=publish()
            except Exception as exc:
                status('retry_report_or_publish_failed',error=str(exc));raise
            status('complete',sha=sha,results=pair,exceptions=errors)
        else:status('A_evaluated',results=pair,exceptions=errors)
if __name__=='__main__':
    if sys.argv[1:]==['check']:validate()
    elif sys.argv[1:] in (['run'],['run','publish']):run('publish' in sys.argv)
    else:raise ValueError('check | run [publish]')
