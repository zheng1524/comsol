"""Audit every loaded pair and first/last-turn evidence from the one native export.
No forward solver and no numerical tuning. CSV output covers all audited designs.
"""
import sys, csv, json
from paths_e import L
from pathlib import Path
import numpy as np
from stability import contact, policy_id, bad_runs
from timing import rig_id
from enrich import rows, save_csv, integral, close, DEST
from screen_batch import CODES

def verify_one(base,c):
    loc=base/'signals'
    summary=next(x for x in rows(base/'summary.csv') if x['code']==c)
    assert summary['state']=='AUDITED' and summary['policy_id']==policy_id() and summary['fixture_id']==rig_id()
    with np.load(L/'traces'/(c+'.npz'),allow_pickle=False) as f:
        t,mag,roll,pitch,floor=[f[k] for k in ('data','mag','roll','pitch','floor')]
    s=np.genfromtxt(loc/(c+'.csv'),delimiter=',',skip_header=1)
    assert s.shape==(1201,38)
    close(s[:,0],np.arange(1201))
    close(s[:,1:4],t[:,2:5]*1e3/t[:,1,None],1.e-7)
    cm=t[:,2:5]*1e3/t[:,1,None]
    close(s[:,14:17],np.c_[roll,pitch,floor],1.e-7)
    close(s[:,18:20],mag[:,1:3]+mag[:,4:6],1e-8)
    close(s[:,20:23],mag[:,4:7],1.e-8)
    close(s[:,23:26]+s[:,26:29],mag[:,1:4],6.e-7)
    close(s[:,29]+s[:,30],s[:,33],1.e-7);close(s[:,31]+s[:,32],s[:,34],1.e-7)
    diag=contact(t)
    e=[x for x in rows(base/'events.csv') if x['code']==c]
    assert len(e)==len(diag['events'])==int(summary['event_count'])
    for r,x in zip(e,diag['events']):
        for k,v in x.items():
            if isinstance(v,str):assert r[k]==v
            elif v is None:assert r[k]==''
            else:close(float(r[k]),v)
    W=t[:,1]*9.81;load=t[:,7]/W;vy=t[:,15]*1e3/t[:,1]
    cp=np.divide(t[:,9]*1e3,t[:,7],out=np.full(len(t),np.nan),where=load>.01)
    weak=np.zeros(len(t),bool)
    for a,b in bad_runs(load<.05):
        if b-a>=7:weak[a:b]=True
    out=[];starts=[]
    for j in range(300,1201):
        i=np.arange(j-1,j-7,-1)
        b=int(i[np.argmin(load[i])]);lhs=(load[i]>=.1)&(load[j]>=.1)&((load[i]>=2)|(load[j]>=2))
        valid=i[lhs]
        x=int(valid[np.argmax(abs(cp[j]-cp[valid]))]) if len(valid) else None
        jump=abs(cp[j]-cp[x]) if x is not None else 0.
        increase=max(0,load[j]-load[b])
        close(s[j,35:],[increase,jump,max(abs(vy[j]-vy[i]))],1.e-6)
        flags=[f for f,test in [('impact_peak',load[j]>3),('impact_rise',increase>2),
                ('loaded_transfer',jump>40),('flight',load[j]<=1e-8),('prolonged_unloading',weak[j])] if test]
        if not flags:continue
        if not starts or j-starts[-1][1]>6:starts.append([j,j])
        else:starts[-1][1]=j
        out.append(dict(code=c,event=len(starts),ms=j,cycle=min(6,(j-300)//150+1),
            phase_deg=((j-300)*2.4)%360,flags=','.join(flags),r_bw=load[j],rise_bw=increase,
            rise_from=b if increase>0 else None,transfer_mm=jump,transfer_from=x,
            cop_before_mm=cp[x] if x is not None else None,cop_now_mm=cp[j] if load[j]>.01 else None,
            lowest_shell_mm=floor[j],vy_mm_s=vy[j],pitch_deg=pitch[j],roll_deg=roll[j]))
    assert starts==[[int(x['first_ms']),int(x['last_ms'])] for x in e]
    turns=[x for x in rows(base/'cycles.csv') if x['code']==c]
    assert len(turns)==6
    parts=[x for x in rows(loc/(c+'_segments.csv')) if x['segment']=='cycle']
    assert len(parts)==6
    arr=[]
    for k,(r,p) in enumerate(zip(turns,parts)):
        a=300+k*150;b=a+150;q=slice(a,b+1);half=slice(a,b+int(k==5))
        mx=a+int(np.argmax(load[half]));mn=a+int(np.argmin(load[half]))
        dx=cm[b,0]-cm[a,0]
        back=np.maximum(-np.diff(cm[q,0]),0).sum()
        for f in [r,p]:close([dx,back],[float(f['dx_mm']),float(f['backtrack_mm'])])
        assert int(r['peak_N_ms'])==mx
        f=integral(t[q,10]);m=integral(mag[q,1]+mag[q,4]);bat=integral(mag[q,4])
        close([f,m],[float(r['friction_x_impulse_mNs']),float(r['magnetic_x_impulse_mNs'])])
        close([f,m,bat],[float(p['friction_mNs']),float(p['magnetic_mNs']),float(p['battery_x_mNs'])])
        loaded=load[q]>.01
        slip=np.divide(t[q,14],t[q,7],out=np.zeros(b-a+1),where=loaded)[:-1].sum()
        close([slip,cm[b,2]-cm[a,2]],[float(r['slip_mm']),float(r['dz_mm'])])
        above2=np.flatnonzero(load[half]>2)
        segs=bad_runs(load[half]>2)
        absact=integral(np.abs(s[q,29:31])).sum()
        arr.append(dict(code=c,cycle=k+1,start_ms=a,end_ms=b,dx_mm=dx,
              forward_path_mm=dx+back,back_mm=back,dz_mm=cm[b,2]-cm[a,2],slip_mm=slip,
              r_max=load[mx],peak_ms=mx,peak_offset_ms=mx-a,peak_angle_deg=(mx-a)*2.4,
              r_min=load[mn],min_ms=mn,min_shell_at_min_r_mm=floor[mn],vy_min_r_mm_s=vy[mn],
              over_2_count=len(above2),max_span_above_2_ms=max([z-y-1 for y,z in segs]+[0]),
              area_above_2_bw_ms=integral(np.maximum(0,load[q]-2)),
              low_support_share=integral(t[q,8])/integral(t[q,7]) if integral(t[q,7])>1.e-12 else None,
              first_core_x_mNs=integral(s[q,23]),second_core_x_mNs=integral(s[q,26]),
              hard_x_mNs=m-bat,battery_x_mNs=bat,battery_y_mNs=integral(mag[q,5]),
              magnetic_x_mNs=m,friction_x_mNs=f,abs_magnetic_x_mNs=integral(abs(mag[q,1]+mag[q,4])),
              abs_friction_x_mNs=integral(abs(t[q,10])),pitch_span_deg=np.ptp(pitch[q]),
              length_x_span_mm=np.ptp(s[q,7]-s[q,4]),delta_ends_y_span_mm=np.ptp(s[q,8]-s[q,5]),
              sum_abs_direct_mNm_ms=absact,abs_total_direct_mNm_ms=integral(abs(s[q,33])),
              flags=r['flags']))
    close(sum(x['dx_mm'] for x in arr),float(summary['S6_mm']))
    close(sum(x['area_above_2_bw_ms'] for x in arr),float(summary['excess_2bw_ms']))
    return out,arr
def review(base):
    flags=[];cycle=[]
    for r in rows(base/'summary.csv'):
        if r['state']!='AUDITED':continue
        c=r['code'];f,a=verify_one(base,c)
        print(c,r['route'],'flags',len(f),'peak offsets(ms)',[z['peak_offset_ms'] for z in a],
              'back(mm)',round(sum(z['back_mm'] for z in a),4),'dz(mm)',round(sum(z['dz_mm'] for z in a),4),
              'x impulses(mNs)',[round(sum(z[k] for z in a),4) for k in ('friction_x_mNs','magnetic_x_mNs','battery_x_mNs')])
        flags.extend(f);cycle.extend(a)
    save_csv(base/'flags.csv',flags,'code event ms cycle phase_deg flags r_bw rise_bw rise_from transfer_mm transfer_from cop_before_mm cop_now_mm lowest_shell_mm vy_mm_s pitch_deg roll_deg'.split())
    if cycle:save_csv(base/'drive.csv',cycle)
if __name__=='__main__':review(DEST)
