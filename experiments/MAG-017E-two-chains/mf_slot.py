"""At a solver boundary use the single slot for the approved pilot; never kill a solver."""
from mf_gate import *
from propose_e import chain_file,get_line
from screen_monitor import active
HOLD_NOTE='temporary slot transfer to G0 pilot after independent check'
def slot(ch,expected):
    # Called only while the controller is waiting for the running solver, far
    # from the return/fold-in boundary. It will stop after normal audit.
    s=load_json(L/'opt_status.json');assert s['stage']=='STARTING' and s['job']==expected
    w=JOBS/expected
    info=load_json(w/'observed.json')
    assert active() and 0<info['step']<800 and not info.get('alert') and not info.get('finished')
    assert time.time()-float(info['epoch'])<2200 and load_json(w/'status.json')['state']=='RUNNING'
    assert s['chain']==ch
    v=get_line(ch);assert not v['pause'] and expected not in v['history']
    if ch=='S':
        assert (S/'plans/G_P_007.json').exists() and not (S/'plans/C_S_007.json').exists()
    if ch=='P':
        assert get_line('S')['pause']==HOLD_NOTE and v['check']['valid'] and not v['trials']
    prior=sha_file(chain_file(ch))
    note=dict(at=now(),event='reserve next verified boundary',chain=ch,in_progress=expected,
         prior_sha=prior,measure=info['step'],no_active_job_changed=True)
    assert prior==sha_file(chain_file(ch))
    v['pause']=HOLD_NOTE;dump(chain_file(ch),v)
    note['new_sha']=sha_file(chain_file(ch))
    dump(F/'handoff'/(ch+'_reserve.json'),note,True)
    print(note)
def release():
    with exclusive(L/'trial.lock'):
        assert not active()
        for ch in 'SP':
            v=get_line(ch)
            if v['pause']==HOLD_NOTE:
                before=sha_file(chain_file(ch))
                v['pause']=None;dump(chain_file(ch),v)
                item=dict(at=now(),event='return slot',chain=ch,prior_sha=before,new_sha=sha_file(chain_file(ch)))
                dump(F/'handoff'/(ch+'_return.json'),item,True)
                print(item)
if __name__=='__main__':
    with exclusive(MF/'pause.lock'):
        if sys.argv[1]=='release':release()
        else:slot(*sys.argv[1:])
