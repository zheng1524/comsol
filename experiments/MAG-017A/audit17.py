"""Trajectory audit, material centers and partial evidence. This never advances a time step."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent/'preserved'))
from score17 import *
from tools.edge17 import expanded,rebind
import argparse,itertools
HERE=ROOT.parent
def emit(name,x):
    table('../../study/'+name,x)
def longest(mask):
    return max([sum(1 for _ in v) for k,v in itertools.groupby(mask) if k] or [0])
def partial(m,r):
    key=r['run_id']
    f=LOC/'raw'/(key+'.npz')
    dest=OUT/'partial'/(key+'.npz')
    if not dest.exists():
        assert filehash(f)==r['raw_sha']
        y=load(f);x=y['x'];R=y['R']
        assert len(x)<321 and int(y['failure'])==r['failure_step']
        cm=(m.mass@x+(m.mb@R[:,:,0,:]))/m.total
        st=y['stats'].copy();st[:,5]/=m.total
        lastj=np.linalg.det(x[-1,m.cells].transpose(0,2,1)@m.grad)
        frac=m.V[:,:3].sum(1)/np.prod(m.h)
        pack(dest,nm=np.rint((x-x[0])*1.e6).astype('i4'),R=R,cm=cm,stats=st,x0=x[0],ids=m.ids,mass=m.mass,mb=m.mb,
             last_j=lastj,fraction=frac,load=np.r_[0.,st[1:,5]/(3*G0)],cop=np.zeros((len(x),2)))
    q=load(dest);roll=np.rad2deg(np.unwrap(np.arctan2(q['R'][:,1,5,1],q['R'][:,1,4,1])))
    J=q['last_j'];a=q['fraction'];j=J.argmin()
    return dict(run_id=key,id=r['id'],reason=r['failed'],failed_step=r['failure_step'],ms=(r['failure_step']-1)*DT,
        saved_to_ms=(len(roll)-1)*3,peak_abs_roll_before_stop=abs(roll).max(),last_roll=roll[-1],last_min_J=J[j],
        last_min_cell_fill=a[j],dense_min_J=J[a>.01].min(),dense_max_J=J[a>.01].max(),
        last_cm=q['cm'][-1],last_interval_weight=q['load'][-1],partial_sha=filehash(dest),raw_sha=r['raw_sha'])
def observe(m,r):
    k=r['run_id'];dest=OUT/'tracks'/(k+'.npz');assert filehash(dest)==r['track_sha']
    y=load(dest);cm=y['cm'];R=y['R'];w=y['load'];st=y['stats']
    np.testing.assert_array_equal(y['ids'],m.ids);np.testing.assert_array_equal(y['mass'],m.mass)
    x=y['x0']+y['nm']*1.e-6
    np.testing.assert_allclose(x[0],m.x0,rtol=0,atol=1.e-10)
    np.testing.assert_allclose((m.mass@x+m.mb@R[:,:,0,:])/m.total,cm,rtol=0,atol=5.1e-7)
    assert np.max(abs(np.diff(y['vy'][160:])+3*G0-st[161:,5]))<1.e-8
    assert cm.shape==(321,3) and r['steps']==40000
    check=grade(cm,R,st,w,y['slip'],read(ROOT/'rules.json'))
    assert digest(check)==digest({a:r[a] for a in check})
    pitch=np.rad2deg(np.unwrap(np.arctan2(R[:,1,4,0],R[:,1,3,0])))
    roll=np.rad2deg(np.unwrap(np.arctan2(R[:,1,5,1],R[:,1,4,1])))
    core=np.stack([m.scatter(m.V[:,j])@x/m.V[:,j].sum() for j in [1,2]],axis=1)
    tm=np.r_[160:321]
    weak=w[160:320]<.10
    low=w[160:320]<.01
    sig=dict(run_id=k,near_free_samples=int(low.sum()),longest_near_free_samples=longest(low),longest_weak_samples=longest(weak),
        min_support_sample=w[160:320].min(),abs_pcb_pitch=abs(pitch[tm]).max(),cm_y_span_mm=np.ptp(cm[tm,1]),
        core1_Y_span=np.ptp(core[tm,0,1]),core2_Y_span=np.ptp(core[tm,1,1]),
        core1_Z_span=np.ptp(core[tm,0,2]),core2_Z_span=np.ptp(core[tm,1,2]),core_deltaY_span=np.ptp(core[tm,0,1]-core[tm,1,1]),
        battery_Y_span=np.ptp(R[tm,0,0,1]),pcb_Y_span=np.ptp(R[tm,1,0,1]),
        cycles_range=np.ptp(r['cycles']),late_minus_early=np.mean(r['cycles'][2:])-np.mean(r['cycles'][:2]))
    phase=[];cycles=[]
    for i in range(4):
        j=160+i*40;u=slice(j,j+40)
        cycles.append(dict(run_id=k,cycle=i+5,dx=cm[j+40,0]-cm[j,0],dz=cm[j+40,2]-cm[j,2],peak_roll=abs(roll[u]).max(),
            lateral_slip=r['slip_mm'][i],support=r['cycle_support'][i],weak=int((w[u]<.1).sum()),air=int((w[u]<=1.e-8).sum()),
            recoil=np.maximum(0,-np.diff(cm[j:j+41,0])).sum(),low_share=(w[u]@y['low'][u])/max(w[u].sum(),1.e-14)))
    for h in range(4):
        j=160+10*h+40*np.arange(4)
        u=(j[:,None]+np.arange(10)).ravel()
        phase.append(dict(run_id=k,start_deg=h*90,dx=np.mean(cm[j+10,0]-cm[j,0]),dz=np.mean(cm[j+10,2]-cm[j,2]),
            pitch=np.mean(pitch[u]),deltaY_cores=np.mean(core[u,0,1]-core[u,1,1]),support=st[u+1,5].mean()/(3*G0),
            low_share=w[u]@y['low'][u]/max(w[u].sum(),1.e-14),weak=int((w[u]<.1).sum())))
    return sig,cycles,phase
def analyze(ongoing=False):
    book=read(OUT/'charges.json')
    assert book['version']==versions() and len(book['attempts'])<=32
    jobs=book['attempts'];order=rows()+expanded();data=[];fail=[];cycles=[];phases=[];extra=[]
    for ref in order:
        k=ref['run_id'];f=OUT/'results'/(k+'.json')
        if ongoing and not f.exists():continue
        r=read(f);m,b=rebind(ref) if k in book.get('edge_tests',{}) else build(ref)
        assert r['status']==jobs[k]['state'] and b['model_id']==r['model_id']
        assert r['cache_key']==digest([b['model_id'],ref['input_id'],book['version']])
        if r['status'] in ('pass','physical'):
            s,c,p=observe(m,r)
            extra.append(s);cycles.extend(c);phases.extend(p)
        else:fail.append(partial(m,r))
        data.append(r);log(k,r['status'],r.get('D',''))
    if not ongoing:
        events=sorted((r[t],v) for r in jobs.values() for t,v in [('epoch',1),('end_epoch',-1)])
        lane=np.cumsum([v for t,v in events])
        assert min(lane)>=0 and max(lane)<=2 and lane[-1]==0
        assert book['elapsed_s']<=3600 and len(data)==len(order)==len(jobs)<=32
        put(HERE/'study'/'budget.json',dict(count=len(jobs),max_parallel=int(max(lane)),seconds=book['elapsed_s'],
            layouts=len({r['id'] for r in data if 'D' in r}),full=sum('D' in r for r in data),valid=sum(r['status']=='pass' for r in data),
            first_all_8T_epoch=max(min(jobs[r['run_id']]['end_epoch'] for r in data if r['id']==n and 'D' in r) for n in set(r['id'] for r in data if 'D' in r))))
    for k,a in [('results',data),('failures',fail),('cycles',cycles),('phases',phases),('movement',extra)]:
        if a:emit(k,a)
if __name__=='__main__':analyze('--ongoing' in sys.argv)
