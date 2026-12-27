"""Numerical audit of the single original arm with a failed 1 ms Newton step. No new design."""
from evidence import *
from verify import verify
from controller import publish

CASE='cores_plus'
TAG='cores_grid'
def registered():
    r=rec(CASE)
    assert filehash(OUT/'prediction.json')==(OUT/'prediction.sha256.md').read_text().split()[0]
    old=source(CASE)
    new,_=generate(CASE,.96,'mixed-extended',.001)
    assert old!=new and old.replace('set("maxiter",16)','set("maxiter",48)')==new
    return dict(case=CASE,design=r['key'],original=r['code'],extended=hashlib.sha256(new.encode('ascii')).hexdigest(),
        reason='Step 523 reached 522.25 ms after a nonlinear retry. Check the size of this numerical effect.',
        rule='Same zero start, shape, time scheme, contact, tolerances and equations. Only increase the nonlinear iteration ceiling 16 to 48. Keep the original main result. Require agreement in sign and signal > 2 times score change, in addition to the frozen screen. If the mesh in time still differs, flag unresolved.')
def consolidate():
    m=read(OUT/'step_protocol.json')
    assert registered()=={k:v for k,v in m.items() if k!='at'}
    p=read(OUT/'prediction.json');row=next(g for g in p['pairs'] if g['name']=='cores')
    primary=compare(row,p['history']);data=rec(TAG);base=rec(CASE)
    assert data['code']==m['extended'] and data['key']==base['key']
    assert data['base_settings']==base['settings'] and data['maxiter']==48
    ans=dict(complete=False,supported=False,old_steps=base['trace']['retimed'],old_D=primary.get('Dplus'),
             new_steps=data['trace'].get('retimed',[]),seconds=duration(TAG),case=TAG)
    if data['state']=='solved' and 'observed' in primary:
        v=audit(TAG);x=track(TAG);y=track(CASE)
        loss=v['values'][0]-primary['Dplus'];actual=v['values'][0]-primary['Dminus']
        lim=max(primary['floor'],2*abs(loss))
        aligned=len(ans['new_steps'])==0 and data['trace']['last'][0]==960
        prefix=np.max(abs(x['nm'][:175]-y['nm'][:175]))
        ok=primary['supported'] and v['ok'] and aligned and prefix<=2 and actual*primary['predicted']>0 and min(abs(actual),abs(primary['observed']),abs(primary['predicted']))>lim
        ans.update(complete=True,aligned=aligned,D=v['values'][0],delta_D=loss,observed=actual,ratio=actual/primary['predicted'],
                   score_reference=lim,through_522ms_peak_nm=prefix,series_max_cm_delta_mm=np.max(abs(x['cm']-y['cm']),axis=0),
                   stable=v['ok'],cycles=v['cycles'],min_J=v['J_min'],support=v['mean_support'],roll=v['roll_deg'],supported=ok)
    put(OUT/'step_check.json',ans)
    return ans

def check():
    if not (TRIAL/(TAG+'.json')).exists():
        assert rec(CASE)['trace']['retimed'] and rec(CASE)['state']=='solved'
        assert remain()>3600 and len([e for e in ledger()['items'] if e['state']=='reserved'])==0
        assert (OUT/'step_protocol.json').exists()
        assert rec(CASE)['key']==restore(CASE)[2]['key']
    status('audit_timestep',label=TAG)
    r=solve(TAG,CASE,.96,'mixed-extended',.001)
    if r['state']=='solved':analyze(r)
    log('step_check',consolidate())
    from report import report
    end=read(OUT/'end.json')
    receipt=LOC/'verified-prediction.json'
    if receipt.exists():end.update(prediction_sha=json.loads(receipt.read_text(encoding='utf-8-sig'))['sha'])
    end.update(after_step_audit=now(),remaining=remain());put(OUT/'end.json',end)
    report('final');verify()
    status('publishing_step_check')
    sha=publish('final')
    status('complete' if sha else 'publish_failed',sha=sha)

if __name__=='__main__':
    if sys.argv[1]=='plan':
        assert not (OUT/'step_protocol.json').exists() and not (TRIAL/(TAG+'.json')).exists()
        put(OUT/'step_protocol.json',dict(at=now(),**registered()))
    elif sys.argv[1] in ('run','wait'):
        if sys.argv[1]=='wait':
            while not read(LOC/'owner.json').get('exit'):
                if remain()<3600:raise Budget('insufficient budget for step audit')
                time.sleep(10)
        with exclusive():check()
    else:raise ValueError('plan or run')
