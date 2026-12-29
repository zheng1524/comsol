"""Independent eligibility and diagnostics. No solver. Does not release any HOLD."""
from paths_e import *
from screen_batch import next_case, bind, LOCAL, CODES, ROSTER
from summarize import case, report
from stability import policy_id
from forward_window_017d import NOTE
from helpers.tilt_pullback import tilt
from motion_screen import _markers

def verify_screen(c):
    plan,ip=check_core()
    assert c in CODES
    w=R/c
    st=load_json(w/'status.json')
    meta=bind(w,plan,ip[c]);proc=load_json(w/'process.json')
    assert st['state']=='AUDITED' and proc['rc']==0 and proc['log_sha']==st['log_sha']==sha_file(w/'batch.log')
    assert (w/'Robot17.class').is_file() and load_json(w/'reserved.json')['sha_java']==meta['sha_java']
    obs=load_json(LOCAL/'monitor'/c/'progress.json')
    assert obs['cores']==[8] and obs['done_marker'] and obs['version_61'] and not obs.get('alert')
    assert obs.get('finished') and (obs['exit_code']==0 or c=='B0')
    a=load_json(w/'motion.json')
    steps=load_json(w/'steps.json');n=steps['evidence']['records']
    assert steps['ok'] and not any(steps['first_'+k] for k in ('nlfail','tfail','retiming'))
    assert n==1200 or (n==1201 and steps['notice']==NOTE and steps['evidence']['steps_through_end']==1200)
    r,cy,work=case(w,c,ROSTER[c],st)
    assert not a['pending'] and a['stability']['policy_id']==policy_id()
    tr=np.loadtxt(w/'trace.csv',delimiter=',',skiprows=1)
    np.testing.assert_allclose(tr[:,0],np.arange(1201)/1000,atol=1e-8,rtol=0)
    dx=np.diff(tr[300::150,1])
    np.testing.assert_allclose(dx,[v['dx_mm'] for v in cy],atol=1e-9,rtol=0)
    assert abs(dx.sum()-r['S6_mm'])<1e-8
    m=float(load_json(LOCAL/'prepared'/c/'mapping.json')['mg'])*1e-6
    bw=tr[:,4]/(m*9.81)
    rise=max(float(np.max(bw[300:]-bw[300-k:1201-k])) for k in range(7))
    assert abs(r['peak_bw']-max(bw[300:]))<1e-7 and abs(r['rise_bw']-rise)<1e-7
    if c=='B0':
        raw=load_json(LOCAL/'B0_direct_017e.json')
        rec=load_json(LOCAL/'report/B0_window_result.json')
        assert rec==load_json(LOCAL/'B0_before_window_fix/preview.json')==load_json(w/'window_recovery.json')
        assert rec['solver_launches_during_recovery']==0 and rec['log_sha']==raw['source_sha256']==st['log_sha']
        for k in ('S6_mm','peak_bw','peak_ms','rise_bw'):
            assert abs(r[k]-rec[k])<1e-8 and abs(rec[k]-raw['max_rise_bw' if k=='rise_bw' else k])<1e-8
        dump(SCREEN/'B0_recovered.json',rec)
    record=dict(code=c,route=r['route'],failed=r['failed'],S6_mm=r['S6_mm'],cycles_mm=dx,
                peak_roll_deg=r['peak_roll_deg'],peak_side_mm=r['peak_side_mm'],peak_bw=r['peak_bw'],
                rise_bw=r['rise_bw'],event_count=r['event_count'],support_residual=r['support_residual_mg'],
                steps=n,notice=steps.get('notice'),frames=len(tr),newton=meta['newton'],cores=obs['cores'],
                wall_s=obs['elapsed_s'],solver_s=obs['solve_s'],peak_mib=obs['peak_mib'],
                time_start=obs['started'],time_end=obs['finished'],log_sha=st['log_sha'],manifest=meta,
                motion_sha=sha_file(w/'motion.json'),motion_checks=a['checks'])
    dump(SCREEN/'checks'/(c+'.json'),record)
    print(c,r['route'],r['failed'],round(r['S6_mm'],5),'peak',round(r['peak_bw'],4),'rise',round(peak_rise:=r['rise_bw'],4),
          'roll',round(r['peak_roll_deg'],4),'balance',round(r['support_residual_mg'],6),'steps',n,'events',r['event_count'])
    return record
if __name__=='__main__':
    verify_screen(sys.argv[1])
    print('Next:',next_case(LOCAL))
