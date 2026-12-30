"""Checked, restartable, single-slot controller. Every dispatch depends on fresh data.
No solver calls when an original reservation or core integrity failure is unresolved.
"""
from paths_e import *
from endpoint_e import run_one,cap,count,ok_budget
from screen_monitor import exclusive,active
from screen_batch import LOCAL,next_case
from selection_e import select
from propose_e import (chain_file,get_line,ensure_lines,probe,repeat_case,prep_check,offer,cross,
                        plan_for,record_effects,incorporate,metrics)
import traceback,psutil,shutil
def info(stage,**more):
    row=dict(at=now(),stage=stage,pid=os.getpid(),launched=count(),**more)
    dump(L/'opt_status.json',row)
    print(now(),stage,more,flush=True)
def save(line):dump(chain_file(line['chain']),line)
def archived(plan,line):
    if plan['name'][0]==line['root'][0]:return False
    assert plan['chain']=='P' and plan['name'][0]=='G' and line['root']=='H0'
    assert plan['name'] in get_line('P_G0')['history']
    return True
def refresh():
    """Incorporate only audited, not-yet-processed plan ids in their actual order."""
    for p in sorted((S/'plans').glob('*.json'),key=lambda f:load_json(f)['time_epoch']):
        plan=load_json(p);name=plan['name'];line=get_line(plan['chain'])
        if archived(plan,line):continue
        if name in line['history']:continue
        w=JOBS/name
        if not w.exists():continue
        if not (w/'status.json').exists():raise RuntimeError('unresolved existing folder '+name)
        state=load_json(w/'status.json')['state']
        if state=='AUDITED' and (S/'children'/name/'audit.json').exists():
            line=incorporate(line,plan)
            save(line)
            info('INCORPORATED',job=name,role=plan['role'],parent=line['parent'],radius=line['radius'],
                 accepted=line['accepted'],pause=line['pause'])
        elif state=='STOPPED' and (w/'independent_review.json').exists():
            review=load_json(w/'independent_review.json')
            assert review['isolated'] and review['log_sha']==sha_file(w/'batch.log')
            line['history'].append(name);line['skip'].append(name)
            line['pause']='independent failure, review remaining chart';save(line)
        else:raise RuntimeError('existing '+state+' requires review '+name)
def outstanding():
    for f in sorted((S/'plans').glob('*.json')):
        plan=load_json(f)
        line=get_line(plan['chain'])
        if not archived(plan,line) and plan['name'] not in line['history']:return plan
def stage(line):
    if line['finished'] or line['pause']:return 99
    if line['root']=='H0' and line.get('protocol_change'):
        if not line['probes']:return 0
        if len(line['accepted'])>=3 or len(line['trials'])>=4:return 99
        return 7+len(line['trials'])
    if line['chain']=='S' and line.get('protocol_change'):
        if len(line['accepted'])>=2 or len(line['trials'])>=3:return 99
        if line['accepted']:return 12
    for i in range(5):
        if i not in line['probe_axes'] and i not in line['failed_directions']:return i
    if line['repeat'] is None:return 5
    if not line['check']:return 6
    if len(line['accepted'])>=3 or len(line['trials'])>=4:return 99
    return 7+len(line['trials'])
def prepare_one(line,s):
    if s<5:return probe(line,s)
    if s==5:return repeat_case(line)
    if s==6:return prep_check(line)
    if line['root']=='H0' and line.get('protocol_change'):
        from h_rebase import h_offer
        job,diag=h_offer(line)
    else:job,diag=offer(line)
    if job is None:
        id0=line['chain']+'_'+str(len(line['history']))
        dump(S/'offline'/(id0+'.json'),diag)
        line['pause']='review no forecast above error or active guard';save(line)
        info('LOCAL_REVIEW',chain=line['chain'],reason=line['pause'])
    return job
def prep_controls():
    line=get_line('P')
    if line['accepted']:
        for c in ('10','01'):
            if c in line['controls']:continue
            job,prior=cross(line,c)
            if prior:
                line['controls'][c]=prior;save(line)
                continue
            return job
        record_effects(line)
    line=get_line('S')
    if not line['accepted'] or line.get('advance_control'):return
    selected=max(line['accepted'],key=lambda c:load_json(S/'decisions'/(c+'.json'))['raw_improvement'])
    p=plan_for(selected)
    goal=p['actual_radius']
    l=dict(line,radius=goal)
    job,diag=offer(l,True,p['parent'])
    dump(S/'offline'/'S_control.json',dict(compared=selected,target_norm=goal,diagnostics=diag))
    if job is not None:return job
    if 'reuse' in diag:line['advance_control']=diag['reuse'];save(line)
def review_lines():
    ensure_lines();refresh()
    lines=[get_line(ch) for ch in ('P','S')]
    for x in lines:
        info('STATUS',chain=x['chain'],root=x['root'],parent=x['parent'],history=len(x['history']),
             accepted=x['accepted'],pause=x['pause'],next_step=stage(x))
def dispatch(mode,end):
    assert __debug__
    check_core()
    assert next_case(LOCAL) is None
    if not (S/'selection.json').exists():select()
    ensure_lines()
    while True:
        refresh()
        if count()>=min(end,cap()['max_launches']) or time.time()+cap()['min_remaining_s']>cap()['stop_epoch']:
            info('BOUND',max_jobs=min(end,cap()['max_launches']));return
        assert not active()
        job=outstanding()
        if job is None:
            if mode=='controls':
                job=prep_controls()
                if job is None:info('CONTROLS_DONE');return
            else:
                lines=[get_line(ch) for ch in ('P','S')]
                line=min(lines,key=stage);s=stage(line)
                limit=5 if mode=='probes' else (7 if mode=='checks' else 99)
                if s>=limit:
                    info('DECISION_POINT',P=lines[0]['pause'],S=lines[1]['pause'],next_step=s);return
                if count()>=cap()['max_launches']-3 and get_line('P')['accepted']:
                    info('CONTROLS_RESERVED');return
                info('DESIGN',chain=line['chain'],step=s,base=line['parent'])
                try:job=prepare_one(line,s)
                except (ValueError,ArithmeticError,AssertionError) as exc:
                    if outstanding():raise
                    with (L/'static_exceptions.txt').open('a',encoding='utf8') as stream:traceback.print_exc(file=stream)
                    line['pause']='offline review '+type(exc).__name__+' stage '+str(s);save(line)
                    info('LOCAL_REVIEW',chain=line['chain'],reason=line['pause'])
                    continue
                if job is None:continue
        assert not (JOBS/job['name']).exists()
        assert not get_line(job['chain'])['pause'] or job['role'] in ('cross','advance_control')
        info('STARTING',job=job['name'],role=job['role'],chain=job['chain'],used=count(),limit=cap()['max_launches'])
        run_one(job['name'])
        info('AUDITED',job=job['name'],role=job['role'])
if __name__=='__main__':
    import argparse
    parser=argparse.ArgumentParser()
    parser.add_argument('mode',choices=['status','probes','checks','updates','controls'])
    parser.add_argument('--through',type=int,default=24)
    args=parser.parse_args()
    with exclusive(L/'trial.lock'):
        try:
            if args.mode=='status':review_lines()
            else:dispatch(args.mode,args.through)
        except BaseException as ex:
            info('INSPECT',reason=str(ex)[:180]);raise
