"""Prepare only the next holdout input during the OTHER solver's run.
No solver operations. No edits to reserved plans, budgets, observations or chain state.
An already running dispatch will discover the outstanding plan via driver_e.refresh.
"""
from propose_e import *
from screen_monitor import exclusive,psutil
from endpoint_e import cap,ok_budget
def prepare(ch):
    line=get_line(ch)
    if line['check'] or line['pause'] or any(plan_for(p.stem)['role']=='check'
             for p in (S/'plans').glob('*_'+ch+'_*.json')):return True
    status=load_json(L/'opt_status.json')
    if status['stage'] in ('INSPECT','DECISION_POINT','BOUND','CONTROLS_RESERVED'):raise ValueError(status)
    assert psutil.pid_exists(status['pid'])
    if status['stage']!='STARTING' or not line['repeat']:return False
    if status['chain']==ch:return False
    other=status['job'];w=JOBS/other
    if not (w/'observed.json').exists():return False
    obs=load_json(w/'observed.json')
    if obs.get('finished') or obs.get('alert') or obs.get('step',0)>=800:return False
    assert load_json(w/'status.json')['state']=='RUNNING'
    assert plan_for(other)['role']==('repeat' if ch=='P' else 'check')
    assert line['probe_axes']==list(range(5)) and line['repeat']['exact_route']
    ok_budget();check_core()
    print(now(),ch,'prospective joint check during',other,flush=True)
    job=prep_check(line)
    assert job['role']=='check' and (S/'plans'/(job['name']+'.json')).exists()
    assert not (JOBS/job['name']).exists()
    print(now(),ch,'awaiting original single-slot controller',job['name'],flush=True)
    return True
if __name__=='__main__':
    with exclusive(L/'prepare.lock'):
        for ch in 'PS':
            while time.time()<cap()['stop_epoch']:
                if prepare(ch):break
                time.sleep(15.)
