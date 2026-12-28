"""Explicit foreground checkpoints. Only the requested group can start here."""
from judge import *
from gate import stop_text
def safeties():
    assert __debug__ and P['deadline_s']<=28800 and P['max_launches']<=18 and P['parallel']<=4
    assert read(OUT/'dry_test.json')['restart_denied'] and len(read(OUT/'static/B_transpose.json'))==3
    assert abs(read(OUT/'offline.json')['S6']-15.913771)<.0000005
    assert read(OUT/'static/B1.json')['key']==restore('B1')[2]['key']
    if [i for i in ledger()['items'] if i['state']=='reserved']:raise Halt('reconcile unfinished launch first')
def first():
    safeties()
    assert not ledger()['items']
    snap=resources(1)
    assert snap['disk_work_gib']>3 and snap['disk_system_gib']>1 and snap['free_gib']>1 and not snap['other_solvers']
    put(OUT/'resources/F2.json',snap)
    def inspect_first(r):
        try:
            if r['state']=='solved':
                a=analyze(r)
                old=load(ROOT.parent/'MAG-017B/study/evidence/B1v.npz')
                diff=abs(old['cm']-load(OUT/'evidence/F2A.npz')['cm']).max()
                assert a['ok'] and diff<.005 and abs(a['D6']-read(OUT/'offline.json')['D6'])<.001
                log('baseline OK',a['S6'],diff)
                return
        except Exception:
            (WORK/r['label']/'audit_error.log').write_text(traceback.format_exc(),encoding='utf8')
        gates.freeze('F2',r['label'],r.get('issue','baseline audit'))
        log(stop_text(gates.state()))
    group_run([('F2A','B1',P['forward']['F2'][0],'forward',.96,'F2','F2',False,'')],inspect_first)
if __name__=='__main__':
    with exclusive():first()
