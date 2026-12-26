"""Single owner, fixed origin and physical inputs. Resume only with the original ledger."""
from judge import *
import shutil
FILES=['Robot15.java','config.json','protocol.json','mapping.py','geometry.py','solid.py','native.py','judge.py','surface.py','moves.py',
       'study/lattice.npz','study/selection.json','study/plans/R1_directions.json','study/checks/impact.json','study/sensitivity.json']
def validate():
    s=read(OUT/'selection.json')
    assert s['count']<=P['self'] and s['elapsed']<=P['self_s']
    name=s['selected']
    impact=read(AUD/'impact.json')
    assert impact['name']==name and impact['ok'] and impact['through_ms']==90
    assert read(OUT/'sensitivity.json')['verified_gradient']==False
    a=read(OUT/'plans/R1_directions.json')
    assert a['parent']==name and a['fixed']==filehash(FIXED)
    assert a['condition']<3 and len(a['rows'])==4
    for k in [name]+[t['name'] for t in a['rows']]:
        d,u,r=restore(k);imp=read(OUT/'imports'/(k+'.json'))
        assert r['geometry']['ok'] and imp['key']==r['key']
        m=mesh(k);assert m['tb'].shape[1]==10
    b=ledger()
    assert sum(q['kind']=='short' for q in b['items'])<=3 and sum(q['kind']=='full' for q in b['items'])<=12
    assert not any(q['state']=='reserved' for q in b['items']),'unsettled job'
    assert len(set(q['label'] for q in b['items']))==len(b['items'])
    if not any(q['kind']=='full' for q in b['items']):assert enough(4,7)
    assert impact['settings']==digest([S,P,filehash(ROOT/'Robot15.java'),filehash(FIXED)])
    k=OUT/'frozen.json'
    key={f:filehash(ROOT/f) for f in FILES}
    if k.exists():assert read(k)['files']==key,'changed study inputs'
    else:put(k,dict(at=now(),files=key,model=S['model'],method='COMSOL differences',baseline=name))
    log('preflight passed',name,'headroom',round(remain()))
    return name
def publish(phase):
    exe=shutil.which('pwsh.exe') or 'pwsh.exe'
    for i in range(2):
        rc=subprocess.run([exe,'-NoProfile','-File',str(ROOT/'publish.ps1'),phase],cwd=ROOT).returncode
        if not rc:return read(LOC/f'verified-{phase}.json')['sha']
        if i==0:time.sleep(15)
    raise RuntimeError('publication or readback failed')
def main():
    with exclusive():
        name=validate()
        problem=None
        try:
            status('baseline')
            q=analyze(solve('baseline',name))
            assert q['settings']==read(AUD/'impact.json')['settings']
            if not q['ok']:raise ValueError('baseline rejected '+str(q['failed']))
            status('baseline_passed')
            from optimize import execute
            execute(name)
        except Exception as ex:
            problem=repr(ex)[:320];traceback.print_exc()
            put(OUT/'stop.json',dict(at=now(),error=problem))
        status('final_report',problem=problem)
        try:
            from report import render
            render('final')
            status('publishing')
            head=publish('final')
        except Exception as ex:
            status('delivery_failed',reason=repr(ex)[:180]);raise
        status('complete' if not problem else 'stopped_and_published',sha=head,problem=problem)
if __name__=='__main__':
    if sys.argv[1:]==['check']:validate()
    elif sys.argv[1:]==['run']:main()
    else:raise ValueError('check | run')
