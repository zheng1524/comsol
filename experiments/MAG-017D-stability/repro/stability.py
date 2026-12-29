"""Sampled contact vetoes. Reference support position is not a moving material point."""
from pathlib import Path
import numpy as np
import json,hashlib
from timing import SAMPLE_MS,START,NFRAMES,FRAMES_PER_CYCLE as FPC, LAST

source=Path(__file__).with_name('limits.json')
P=json.loads(source.read_text(encoding='utf-8-sig'))
def policy_id():
    here=source.parent
    return hashlib.sha256(b''.join((here/k).read_text(encoding='utf-8-sig').encode('utf8')
               for k in ['limits.json','stability.py','motion_screen.py'])).hexdigest()

def bad_runs(mask):
    z=np.flatnonzero(np.diff(np.r_[0,np.asarray(mask,dtype=int),0]))
    return z.reshape(-1,2)

def contact(t):
    if SAMPLE_MS!=1 or t.shape!=(NFRAMES,22) or not np.isfinite(t).all():
        raise ValueError('Full one-millisecond time series required')
    np.testing.assert_allclose(t[:,0]*1000,np.arange(NFRAMES),rtol=0,atol=1e-5)
    W=t[:,1]*9.81
    if np.min(W)<=0:raise ValueError('invalid weight')
    r=t[:,7]/W
    if (r.min() < -1e-8 or (t[:,8]/W).min() < -1e-8 or
            np.max((t[:,8]-t[:,7])/W)>1e-8):raise ValueError('normal load partition')
    vy=1e3*t[:,15]/t[:,1]
    x=np.divide(1e3*t[:,9],t[:,7],out=np.full_like(r,np.nan),where=r>.01)
    if np.any((x < -1.001)|(x>101.001)):raise ValueError('reference support center outside grid')
    K=P['window_ms']
    # Windows end at each sample; for the first milliseconds of drive include
    # the preceding preload samples so an onset impulse cannot hide across the cut.
    rise=np.zeros(NFRAMES);arg=np.arange(NFRAMES);jump=np.zeros_like(rise)
    jump_start=arg.copy();dv=np.zeros_like(rise)
    for h in range(1,K+1):
        a=np.arange(NFRAMES-h);b=a+h
        v=r[b]-r[a]
        ok=v>rise[b];rise[b[ok]]=v[ok];arg[b[ok]]=a[ok]
        use=(np.minimum(r[a],r[b])>=P['cop_min_bw'])&(np.maximum(r[a],r[b])>=P['cop_high_bw'])
        q=np.where(use,np.abs(x[b]-x[a]),0.)
        ok=q>jump[b];jump[b[ok]]=q[ok];jump_start[b[ok]]=a[ok]
        dv[b]=np.maximum(dv[b],np.abs(vy[b]-vy[a]))
    drive=slice(START,None);tail=slice(START-P['preload_tail_ms'],START)
    masks=dict(impact_peak=r>P['peak_bw'],impact_rise=rise>P['rise_bw'],
               loaded_transfer=jump>P['cop_jump_mm'],flight=r<=P['zero_bw'],
               prolonged_unloading=np.zeros(NFRAMES,dtype=bool))
    for a,b in bad_runs(r<P['weak_bw']):
        if b-a-1>=P['weak_span_ms']:masks['prolonged_unloading'][a:b]=True
    passes={k:bool(not v[drive].any()) for k,v in masks.items()}
    passes['preload_settled']=not any(v[tail].any() for v in masks.values())
    # Sufficient statistics for offline threshold sensitivity including the preload tail.
    sensitivity=dict(pre_peak=r[tail].max(),pre_rise=rise[tail].max(),
                     pre_other=any(v[tail].any() for k,v in masks.items()
                                   if k not in ('impact_peak','impact_rise')))
    peak=START+int(r[drive].argmax());rate=START+int(rise[drive].argmax())
    critical=np.logical_or.reduce(list(masks.values()))
    intervals=bad_runs(critical[drive])+START
    # Merge closely spaced flags for reporting only. Hard constraints use every sample.
    joined=[]
    for a,b in intervals:
        if joined and a-(joined[-1][1]-1)<=K:joined[-1][1]=b
        else:joined.append([a,b])
    events=[]
    for a,b in joined:
        q=slice(a,b);i=a+np.argmax(r[q]);j=a+np.argmax(rise[q]);z=a+np.argmax(jump[q])
        events.append(dict(first_ms=a,last_ms=b-1,cycle=min(6,1+(a-START)//FPC),
            reason=','.join(k for k,v in masks.items() if v[q].any()),
            peak_bw=r[i],peak_ms=i,rise_bw=rise[j],rise_start_ms=arg[j],rise_end_ms=j,
            loaded_shift_mm=jump[z],shift_start_ms=jump_start[z] if jump[z]>0 else None,
            shift_end_ms=z if jump[z]>0 else None,max_abs_dvy_mm_s=dv[q].max()))
    weak=bad_runs(r[drive]<P['weak_bw'])
    maxima=dict(peak_bw=r[peak],peak_ms=peak,rise_bw=rise[rate],rise_start_ms=arg[rate],
         rise_end_ms=rate,loaded_shift_mm=jump[drive].max(),max_abs_dvy_mm_s=dv[drive].max(),
         min_bw=r[drive].min(),longest_weak_ms=max([b-a-1 for a,b in weak]+[0]),
         event_count=len(events),preload_peak_bw=r[:START].max(),
         excess_2bw_ms=np.sum((np.maximum(r[START:-1]-2.,0)+np.maximum(r[START+1:]-2.,0))*.5))
    by_cycle=[]
    for k in range(6):
        a=START+k*FPC;b=a+FPC+int(k==5);q=slice(a,b)
        by_cycle.append(dict(peak_N_mg=r[q].max(),peak_N_ms=a+np.argmax(r[q]),
          max_rise_bw=rise[q].max(),max_loaded_shift_mm=jump[q].max(),
          min_support_bw=r[q].min(),unloaded_samples=np.sum(masks['flight'][q]),
          flags=','.join(k for k,v in masks.items() if v[q].any())))
    return dict(metrics=maxima,sensitivity=sensitivity,passed=passes,events=events,by_cycle=by_cycle,policy_id=policy_id())
