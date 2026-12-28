"""Supervised entry, isolated concurrent batches and exactly one sealed update."""
from supervise import safeties
from benchmark import *
from gate import stop_text
END=OUT/'end.json'
PLAN=OUT/'plan.json'

def checkpoint(stage):
    from report import render
    from verify import verify
    log('checkpoint',stage)
    try:
        verify(local=True)
    except Exception:
        (LOC/'verify_error.log').write_text(traceback.format_exc(),encoding='utf8')
        if not stopped('ALL'):
            gates.freeze('ALL',stage,'independent audit')
            gates.stop('ALL','复核未通过。保留原始证据，停止依赖任务。')
        stage='stopped-audit'
    try:render(stage)
    except Exception:
        (LOC/'report_error.log').write_text(traceback.format_exc(),encoding='utf8')
        write(ROOT/'REPORT.md','# MAG-017C · '+stage+'\n\n'+'\n\n'.join(stop_text(gates.state()))+
              '\n\n已预约 '+str(len(ledger()['items']))+' 次。详见 study/budget.json 及 study/qc。图表生成异常，原始记录保留。\n')
    try:
        with (LOC/'publish.log').open('ab') as stream:
            p=subprocess.run(['pwsh.exe','-NoProfile','-NonInteractive','-File',str(ROOT/'publish.ps1'),'-Stage',stage],
              cwd=ROOT,stdout=stream,stderr=subprocess.STDOUT,creationflags=subprocess.CREATE_NO_WINDOW,timeout=420)
        log('published',stage,p.returncode)
        put(LOC/'delivery.json',dict(stage=stage,at=now(),verified=p.returncode==0))
    except Exception as ex:
        put(LOC/'delivery.json',dict(stage=stage,at=now(),verified=False,issue=type(ex).__name__))
    if stopped('ALL') and not END.exists():raise Halt('global stop')

def remaining_count():return P['max_launches']-len(ledger()['items'])
def estimated_single(k):return float(np.median(single_times()[k]))
def estimate_update():
    # Allow 2T+8T in series plus candidate and optional control. Never extend launch deadline.
    return estimated_single(fastest())*4.25+420

def test_forward(g,cores,count,branch=None,optional=False):
    branch=branch or g
    if stopped(branch) or skipped(g):return
    if group_record(g) and group_record(g)['ok']:return group_record(g)
    if group_record(g+'X') and group_record(g+'X')['ok']:return group_record(g+'X')
    if not group_record(g) and not runfile(g+'A').exists():
        clock_guard()
        if not resource_ok(g,[cores]*count):
            if g=='F2':raise Budget('baseline resources')
            return skip(g,'可用内存或物理核不足，见资源快照')
        if optional and (remaining_count()<4+count or remain()<estimate_update()+max(estimated_single(2),estimated_single(fastest()))*1.15):
            return skip(g,'为两端伴随、联合验证和可能的对照预留预算')
    q=series(branch,g,'forward',[('B1',cores,'forward',.96)]*count,checkpoint,0 if g=='F2' else estimated_single(fastest())*3)
    if q:checkpoint('checked-'+q['group'])
    return q

def measured_labels():
    return [i for q in batches() if q['ok'] and not stopped(q['branch']) for i in q['labels']
            if rec(i)['end']==.96 and rec(i)['name']=='B1' and valid(rec(i))]
def choose():
    if PLAN.exists():return read(PLAN)
    k=fastest();data=single_times()
    # A simultaneous pair is chosen only if the same concurrency has passed and should save time.
    pair=next((q for q in batches() if q['kind']=='forward' and q['ok'] and q['count']==2
        and q['cores']==[k,k] and not stopped(q['branch'])),None)
    parallel=bool(pair and pair['elapsed']<estimated_single(k)*1.32 and resource_ok('PAIR',[k,k],True))
    plan=dict(selected=k,preliminary_singles=data,parallel=parallel,paired_group=pair['group'] if pair else None,
              planned_at=now(),compare_8T=(k!=2 and remaining_count()>=5 and remain()>estimate_update()+estimated_single(2)*1.72
                and resource_ok('REF8',[2],True)))
    put(PLAN,plan)
    return plan

def optimization(plan):
    if stopped('OPT') or stopped('JOINT') or stopped('CONTROL'):return
    if (OUT/'no_ascent.json').exists():return
    k=plan['selected']
    if plan['compare_8T']:
        ref=series('OPT','REF8','adjoint',[('B1',2,'adjoint',.96)],checkpoint,estimated_single(k)*3)
        if not ref:return
        if not (OUT/'opt_clock.json').exists():checkpoint('checked-REF8')
    path=OUT/'opt_clock.json'
    if not path.exists():
        clock_guard(2)
        put(path,dict(at=now(),epoch=time.time(),cores=k,parallel=plan['parallel']))
    current=read(path)
    if plan['parallel']:
        ab=series('OPT','ADJ','adjoint',[('B1',k,'adjoint',.24),('B1',k,'adjoint',.96)],checkpoint)
        if not ab:return
        lo,hi=map(rec,ab['labels'])
    else:
        ab=series('OPT','A2','adjoint',[('B1',k,'adjoint',.24)],checkpoint)
        if not ab:return
        lo=rec(ab['labels'][0])
        cd=series('OPT','A8','adjoint',[('B1',k,'adjoint',.96)],checkpoint)
        if not cd:return
        hi=rec(cd['labels'][0])
    if 'adjoint_s' not in current:
        current.update(adjoint_s=time.time()-current['epoch'],labels=[lo['label'],hi['label']])
        put(path,current)
    try:
        row=propose(lo,hi,measured_labels())
        if not row:return
        from verify import proposal_check
        proposal_check(row,True)
    except Exception as ex:
        (LOC/'proposal_error.log').write_text(traceback.format_exc(),encoding='utf8')
        gates.freeze('OPT','B2','gradient or post-repair audit '+type(ex).__name__)
        gates.stop('OPT','梯度、静态修复或封存检查未通过，取消候选和对照。')
        checkpoint('stopped-proposal')
        return
    if not row['validate']:return
    if not result_path('B2').exists():
        sample=series('JOINT','J','candidate',[('B2',k,'forward',.96)],checkpoint)
        if not sample:return
        d=decide(sample['labels'][0])
        current.update(round_s=d['epoch']-current['epoch'],until_validation_s=rec(d['validation'])['epoch']-current['epoch'],
                       measured_through=d['at'])
        put(path,current)
        if d['reason']=='reversal':
            gates.freeze('JOINT',d['validation'],'预测向好但实测反向',A=d['A'],P=d['P'])
            gates.stop('JOINT','已独立核对梯度、单位与接触变化。未发现可针对修正的实现错误，停止并保留 B1。')
            checkpoint('stopped-reversal')
            return
        checkpoint('decision')
    d=read(result_path('B2'))
    if d['reason']=='reversal':raise Halt('reversal')
    if not d['accepted'] or (OUT/'control.json').exists():return
    if remaining_count()<1 or remain()<=0: return skip('CTRL','达到预算')
    clock_guard()
    name=shape_only(row)
    ctrl=series('CONTROL','CTRL','control',[(name,k,'forward',.96)],checkpoint)
    if ctrl:decompose(ctrl['labels'][0])

def run(mode):
    safeties()
    assert __debug__ and P['forward']['F2']==[2,1]
    if END.exists():
        log('terminal',read(END));return
    for g in ['F2','P22','F4','F8','P42']:
        if g not in P['forward']:continue
        q=test_forward(g,*P['forward'][g],optional=g=='P42')
        if g=='F2' and not q:raise Halt('baseline stopped')
        if g=='P22' and mode=='pair':return
    if not PLAN.exists():
        k=fastest()
        candidates=['P24','F2R']+(['F'+str(k)+'R'] if k!=2 else [])
        for g in candidates:
            if g=='P24':test_forward(g,*P['forward'][g],optional=True)
            else:
                ref=g[:-1]
                test_forward(g,*P['forward'][ref],branch=ref,optional=True)
        if stopped('F2'):raise Halt('baseline invalid')
    if not stopped('OPT'):
        try:optimization(choose())
        except (Budget,Halt):raise
        except Exception as exc:
            (LOC/'optimization_error.log').write_text(traceback.format_exc(),encoding='utf8')
            branch='CONTROL' if result_path('B2').exists() else ('JOINT' if pred_path('B2').exists() else 'OPT')
            if not stopped(branch):
                gates.freeze(branch,'update',type(exc).__name__)
                gates.stop(branch,'优化验收异常，取消下游任务，禁止盲重跑。')
            checkpoint('stopped-update')
    status='partial' if any(x['status']=='STOPPED' for x in gates.state().values()) else 'completed'
    terminate(status,'queue finished')
def terminate(status,reason):
    b=ledger()
    s=dict(status=status,reason=reason,at=now(),epoch=time.time(),starts=len(b['items']),
           elapsed_s=time.time()-b['epoch'] if b['epoch'] else 0)
    put(END,s);write_event(status)
    checkpoint(status)
def main(mode):
    with exclusive():
        if END.exists():log('terminal. no restart');return
        try:
            run(mode)
        except Budget as e:
            if str(e) in ('elapsed','launches') or remain()<=0 or remaining_count()<=0:
                terminate('budget','stop dispatch')
            else:
                put(OUT/'pause.json',dict(at=now(),reason=str(e)))
                write_event('paused',reason=str(e));checkpoint('pause')
        except Halt as e:
            if 'unfinished' in str(e):
                write_event('locked',reason='unfinished reservation')
                raise
            terminate('partial','persistent stop')
        except Exception as e:
            (LOC/'controller_error.log').write_text(traceback.format_exc(),encoding='utf8')
            if not stopped('ALL'):
                gates.freeze('ALL','scheduler',type(e).__name__)
                gates.stop('ALL','控制器异常。保留证据，禁止自动重启。')
            terminate('partial','controller exception')
if __name__=='__main__':main(sys.argv[1] if len(sys.argv)>1 else 'all')
