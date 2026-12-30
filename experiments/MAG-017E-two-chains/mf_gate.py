"""Predeclare and verify G0 transfer. The two combined designs are completely held out."""
from paths_e import *
from metrics_e import metrics
from screen_monitor import exclusive
F=S/'multifidelity';MF=L/'multifidelity'
CAL=['G_P_%03d'%j for j in range(1,6)]
HOLD=['G_P_007','G_P_008']
CASES=['G0','G_P_004','G_P_005']+HOLD
def fit(x,y):
    x=np.array(x);y=np.array(y)
    return float((x@y)/(x@x))
def score(name):
    q=metrics(name)
    assert q['fixture_id']==metrics('G0')['fixture_id'] and q['policy_id']==metrics('G0')['policy_id']
    return np.array([sum(q['dx'][:j]) for j in [1,2,6]])
def race():
    return load_json(F/'protocol.json')
def known(name):
    return (JOBS/name/'reserved.json').exists() and (S/'children'/name/'audit.json').exists()
def freeze():
    assert not any(known(n) for n in HOLD)
    assert all(known(n) for n in CAL)
    assert all(not (S/'plans'/(x+'.json')).exists() for x in HOLD)
    logs={n:metrics(n)['log_sha'] for n in ['G0']+CAL}
    start=1798602110;end=start+5*3600
    assert start<time.time()<end
    data=np.array([score(n)-score('G0') for n in CAL])
    coeff=fit(data[:,1],data[:,2])
    out=[]
    for j,n in enumerate(CAL):
        other=np.delete(data,j,axis=0);k=fit(other[:,1],other[:,2])
        t=data[j,1]*k
        out.append(dict(name=n,dS1=data[j,0],dS2=data[j,1],dS6=data[j,2],without_this_axis=k,estimate=t,
                  abs_error=abs(t-data[j,2]),same_sign=bool(t*data[j,2]>0)))
    assert all(q['same_sign'] for q in out)
    csv_file(F/'A_calibration.csv',out)
    p=dict(frozen=now(),start_epoch=start,stop_epoch=end,clock_hours=5.,
         start_local='2026-12-30T11:41:50+08:00',stop_local='2026-12-30T16:41:50+08:00',
         max_new_low=6,max_new_full=1,cores=8,concurrent_solver_limit=1,training=CAL,holdout=HOLD,
         logs=logs,root='G0',scope='local net repair and comparative risk only',
         model='delta_S6 = k * delta_S2 fitted through zero relative to G0',
         coefficient=coeff,abs_floor_mm=1.e-5,max_ratio_error=.30,max_low_total_s=600,
         low_mesh=[16,6,5],low_frames=601,low_period_ms=150,low_dt_ms=1,
         low_order=CASES,low_scale_training=CAL[3:],check_mode='changes from own G0',
         low_gates=dict(same_sign_1_and_2=True,no_new_flags=True,roll_agreement='same sign at highest absolute roll',
                   require_positive_dS2_correlation=True,require_correct_order=True,
                   time_cap_s=600,peak_phase_tolerance_ms=15,low_side_share_rms_limit=.15),
         holdout_test='Both directions match, order preserved, same parent, at most 30 percent error on resolved improvements, no missed instability',
         scope_guards='Low results alone never certify six turns, qualification, useful advance or a safety limit')
    dump(F/'protocol.json',p,True)
    print('frozen',p['frozen'],p['stop_local'],'k',coeff,'LOO errors',np.round([q['abs_error'] for q in out],8))
def verify_A():
    p=race()
    assert all(known(n) for n in HOLD)
    for n,val in p['logs'].items():assert metrics(n)['log_sha']==val
    dirs=[];out=[]
    repeat=abs(score('G_P_001')-score('G_P_006'))
    floor=max(p['abs_floor_mm'],5*repeat[2],5*repeat[1]*p['coefficient'])
    for name,kind in zip(HOLD,('check','trial')):
        v=metrics(name);r=load_json(S/'plans'/(name+'.json'))
        assert r['role']==kind and r['parent']=='G0' and v['route']!='HOLD'
        x=np.array(r['coords']);assert min(abs(x))>0
        dirs.append(x/np.linalg.norm(x))
        d1,d2,d6=score(name)-score('G0')
        pred=d2*p['coefficient']
        err=abs(d6-pred)/max(floor,abs(d6))
        ok=bool(min(abs(d6),abs(pred))>floor and d6*pred>0 and err<=p['max_ratio_error'] and
                not set(v['failed'])-{'net'})
        out.append(dict(name=name,actual_norm=r['actual_radius'],dS1=d1,dS2=d2,dS6=d6,estimated_S6_change=pred,
           abs_error_mm=abs(d6-pred),relative_error=err,roll_deg=v['roll_deg'],peak_bw=v['peak_bw'],
           peak_ms=v['peak_ms'],log_sha=v['log_sha'],ok=ok))
    cosine=float(dirs[0]@dirs[1])
    order=bool((out[1]['dS6']-out[0]['dS6'])*(out[1]['dS2']-out[0]['dS2'])>0)
    passed=all(q['ok'] for q in out) and order and cosine>.995
    rec=dict(finished=now(),passed=passed,order=order,cosine=cosine,floor_mm=floor,repeat=repeat,holdout=out)
    csv_file(F/'A_holdout.csv',out)
    dump(F/'A.json',rec,True)
    print('Phase A',rec)
def enough(seconds,kind='low'):
    p=race();remaining=p['stop_epoch']-time.time()
    assert remaining>=seconds,('time limit',remaining,seconds)
    assert len(list((MF/kind).glob('*/reserved.json')))<p['max_new_'+kind]
    assert load_json(F/'A.json')['passed']
    if kind=='full':assert load_json(F/'B.json')['passed']
if __name__=='__main__':
    with exclusive(MF/'gate.lock'):
        {'freeze':freeze,'holdout':verify_A}[sys.argv[1]]()
