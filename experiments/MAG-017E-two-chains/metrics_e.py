"""Numerical gates precede every use. The unmodified hard screen always has priority."""
from paths_e import *
from scipy.special import logsumexp
from stability import contact, policy_id, bad_runs
from timing import rig_id
from motion_screen import _markers, _rigid
from helpers.tilt_pullback import tilt
from functools import lru_cache

def sm(x,k=120.):
    # Mean-normalized smooth maximum, in dimensionless units.
    a=np.ravel(x)
    return float((logsumexp(k*a)-np.log(a.size))/k)
def spans(mask):
    return [[int(a),int(b-1)] for a,b in bad_runs(mask)]
def unpack(name,full=False):
    w=get_run(name)
    st=load_json(w/'status.json')
    assert st['state']=='AUDITED' and sha_file(w/'batch.log')==st['log_sha']
    with np.load(w/'audit_mesh.npz',allow_pickle=False) as z:g=dict(z)
    assert sha_file(w/'audit_mesh.npz')==load_json(w/'manifest.json')['sha_audit_mesh']
    t=[];mag=[];u=[]
    with (w/'batch.log').open('rb') as f:
        for line in f:
            if line.startswith(b'M17 DATA '):t.append(np.fromstring(line[9:],sep=' '))
            if line.startswith(b'M17 MAG '):mag.append(np.fromstring(line[8:],sep=' '))
            if line.startswith(b'M17 NODE ') and full:
                row=np.fromstring(line[9:],sep=' ')
                assert row[0]==len(u)
                u.append(row[1:].reshape(3,-1).T*1.e-6)
    t,mag=np.array(t),np.array(mag)
    assert t.shape==(1201,22) and mag.shape==(1201,14)
    assert np.isfinite(t).all() and np.isfinite(mag).all()
    np.testing.assert_allclose(t[:,0]*1e3,np.arange(1201),rtol=0,atol=1e-5)
    np.testing.assert_allclose(t[:,0],mag[:,0],rtol=0,atol=1e-8)
    if full:assert len(u)==1201 and np.max(abs(u[0]))==0
    return g,t,mag,np.array(u)
def side_metrics(cm,cy):
    side=np.maximum(abs(cm[300:,2]-cm[300,2]),np.r_[np.zeros(300),abs(cm[600:,2]-cm[600,2])])
    dz=np.array([r['dz_mm'] for r in cy]);sl=np.array([r['slip_mm'] for r in cy])
    slide=[min(abs(dz[i])/.35,abs(dz[i+1])/.35,sl[i]/.5,sl[i+1]/.5)-1 if dz[i]*dz[i+1]>0 else -1 for i in range(5)]
    return side,max(slide)
def decay(dx):
    a=np.mean(dx[2:4]);b=np.mean(dx[4:])
    p=min(.75*a-b,a-b-.08)
    q=min(dx[3]-dx[4],dx[4]-dx[5],.7*max(dx[2:])-dx[5],max(dx[2:])-dx[5]-.08)
    return max(p,q)/.08
def build_metrics(name):
    w=get_run(name)
    a=load_json(w/'motion.json');s=load_json(w/'steps.json')
    meta=load_json(w/'manifest.json')
    assert not a['pending'] and meta['fixture_id']==rig_id() and s['ok']
    assert s['evidence']['records'] in [1200,1201] and meta['newton']=='hnlin' and meta['canonical']
    g,t,mag,u=unpack(name,True)
    cm=t[:,2:5]*1000/t[:,1,None]
    np.testing.assert_allclose((g['mass']/g['mass'].sum())@(g['x']+u),cm,atol=1.e-6,rtol=0)
    cy=a['cycles'];dx=np.diff(cm[300::150,0]);score=cm[1200,0]-cm[300,0]
    np.testing.assert_allclose([dx.sum(),a['S6_mm']],[score]*2,atol=1.e-8,rtol=0)
    np.testing.assert_allclose([c['dx_mm'] for c in cy],dx,atol=1.e-8,rtol=0)
    p=g['pcb_markers_mm']
    pos=_markers(g,p,u)(0,1201);roll=tilt(p,pos,derivative=False)
    att,_,_=_rigid(g,p,u)
    assert abs(roll['peak_roll_deg']-a['peak_roll_deg'])<1.e-7
    assert roll['upright']==a['checks']['upright']
    angle=roll['roll_deg'];up=att[:,1,1]
    pitch=np.degrees(np.unwrap(np.arctan2(att[:,1,0],att[:,0,0])))
    W=t[:,1]*9.81;r=t[:,7]/W
    cop=np.divide(t[:,9]*1000,t[:,7],out=np.full(1201,np.nan),where=r>.01)
    vy=t[:,15]/t[:,1]*1e3
    rise=np.zeros(1201);transfer=np.zeros(1201)
    for lag in range(1,7):
        b=np.arange(lag,1201);h=b-lag
        rise[b]=np.maximum(rise[b],r[b]-r[h])
        mask=(np.minimum(r[b],r[h])>=.1)&(np.maximum(r[b],r[h])>=2.)
        transfer[b]=np.maximum(transfer[b],np.where(mask,abs(cop[b]-cop[h]),0.))
    k=a['stability']['metrics']
    assert a['stability']['policy_id']==policy_id()
    C=slice(300,None)
    np.testing.assert_allclose([r[C].max(),rise[C].max(),transfer[C].max()],
      [k['peak_bw'],k['rise_bw'],k['loaded_shift_mm']],rtol=0,atol=1.e-9)
    def avg(v):return .5*(v[600:-1]+v[601:]).mean()
    support=avg(r);pred=1+(vy[-1]-vy[600])/5886.-avg(mag[:,2]+mag[:,5])/W[600:].mean()
    np.testing.assert_allclose([support,pred],[a['steady_support_mg'],a['momentum_support_mg']],rtol=0,atol=1.e-7)
    dz,slide=side_metrics(cm,cy);assert abs(dz.max()-a['peak_side_mm'])<1.e-9
    zero=r<=1.e-8;weak=r<.05
    peak_events=a['stability']['events']
    first300=300+int(np.argmax(r[C]));least=300+int(np.argmin(r[C]))
    assert first300==k['peak_ms']
    # Weak support is tested by seven consecutive samples spanning 6 ms.
    weak_windows=np.lib.stride_tricks.sliding_window_view(r[294:],7).max(axis=1)
    weak_depth=(.05-weak_windows)/.05
    min_n=(.05-r[C])/.05
    # A flight interval gets an additional velocity-sensitive contact-loss severity.
    # This only serves as a surrogate on already failed parents.
    no_support=zero[C]
    missing_v=np.where(no_support,abs(vy[C])/100.,0.)
    raw=dict(tilt=abs(angle).max()/12-1,upright=-up.min(),
      side_exc=dz.max()/2-1,side_slide=slide,impact_peak=r[C].max()/3-1,
      impact_rise=rise[C].max()/2-1,loaded_transfer=transfer[C].max()/40-1,
      flight=(float(max(missing_v))+(no_support.sum()/900.) if no_support.any() else -min(1.,r[C].min()/.05)),
      prolonged_unloading=weak_depth.max()+(k['longest_weak_ms']/900 if k['longest_weak_ms']>=6 else 0),
      mean_support=max(abs(support-1),abs(pred-1))/.2-1,
      net=max(-score/6,-min(dx[2:]))/.1,steady=decay(dx))
    soft=dict(raw)
    soft.update(tilt=sm(abs(angle)/12-1),upright=sm(-up),side_exc=sm(dz/2-1),
            impact_peak=sm(r[C]/3-1),impact_rise=sm(rise[C]/2-1),
            loaded_transfer=sm(transfer[C]/40-1),
            prolonged_unloading=sm(weak_depth)+max(0.,k['longest_weak_ms']-5)/900.,
            flight=sm(min_n-1+missing_v) + no_support.sum()/900.)
    # Hard margin signs and all near-active sample locations are retained separately.
    raw={x:float(v) for x,v in raw.items()};soft={x:float(v) for x,v in soft.items()}
    failed=[]
    for label in a['failed']:
        if label=='side':failed.extend([x for x in ('side_exc','side_slide') if raw[x]>0])
        else:failed.append(label)
    if a['route']!='HOLD':
        assert set(failed).issubset(raw)
        for key,val in raw.items():
            if abs(val)>1e-8:assert (key in failed)==(val>0),(name,key,val,failed)
        assert a['eligible']==(not failed)
    sign=np.sign(angle[roll['peak_ms']])
    # Only native samples enter the report. All gaps are blank for negligible support.
    roll_over=abs(angle)>12.
    signal_dir=S/'traces'
    col='ms X_mm Y_mm Z_mm dx_since_300_mm vy_mm_s roll_deg pitch_deg up_cos N_over_W cop_ref_mm low_share positive_rise_W loaded_transfer_mm friction_x_N magnetic_x_N magnetic_y_N battery_x_N battery_y_N'.split()
    sig=np.column_stack((np.arange(1201),cm,cm[:,0]-cm[300,0],vy,angle,pitch,up,r,cop,
             np.divide(t[:,8],t[:,7],out=np.full(1201,np.nan),where=r>.01),rise,transfer,t[:,10],
             mag[:,1]+mag[:,4],mag[:,2]+mag[:,5],mag[:,4],mag[:,5]))
    assert sig.shape==(1201,len(col))
    f=io.StringIO();writer=csv.writer(f,lineterminator='\n');writer.writerow(col)
    for x in sig:writer.writerow([format(v,'.12g') if np.isfinite(v) else '' for v in x])
    write_text(signal_dir/(name+'.csv'),f.getvalue())
    rec=dict(name=name,key=meta['key'],sha_table=meta['sha_table'],angles_deg=meta['angles_deg'],
       log_sha=sha_file(w/'batch.log'),fixture_id=rig_id(),policy_id=policy_id(),nsteps=s['evidence']['records'],
       notice=s.get('notice'),samples=len(t),route=a['route'],eligible=a['eligible'],failed=a['failed'],active=failed,
       raw=raw,soft=soft,D=score/6,S6_mm=score,X300=cm[300,0],X1200=cm[-1,0],preload=cm[300,0]-cm[0,0],
       dx=dx,dz=[v['dz_mm'] for v in cy],back=[v['backtrack_mm'] for v in cy],side_mm=max(dz),
       roll_deg=roll['peak_roll_deg'],roll_signed=angle[roll['peak_ms']],roll_at=roll['peak_ms'],
       over_tilt_spans=spans(roll_over),over_tilt_n=int(roll_over.sum()),
       over_tilt_ms=sum(j-i for i,j in spans(roll_over)),up_min=up.min(),
       support=support,pred_support=pred,residual=support-pred,slip_mm=a['slip_mm'],
       zero_n=int(no_support.sum()),zero_spans=[[i+300,j+300] for i,j in spans(no_support)],
       worst_weak_ms=294+int(weak_depth.argmax())+6,
       min_r_ms=least,transfer_time=300+int(np.argmax(transfer[C])),side_at=300+int(dz.argmax()),
       events=peak_events,checks=a['checks'],**k)
    dump(S/'metrics'/(name+'.json'),rec)
    print(name,rec['route'],rec['active'],'S6 %.6f roll %.5f peak %.4f rise %.4f'%(score,rec['roll_deg'],k['peak_bw'],k['rise_bw']),flush=True)
    return rec
def metrics(name):
    file=S/'metrics'/(name+'.json')
    if not file.exists():return build_metrics(name)
    v=load_json(file)
    assert v['log_sha']==load_json(get_run(name)/'status.json')['log_sha']
    return v
if __name__=='__main__':
    for name in sys.argv[1:]:build_metrics(name)
