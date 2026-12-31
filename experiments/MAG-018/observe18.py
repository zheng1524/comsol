"""Audit COMSOL exports, reconstruct rigid pose and signed body-frame displacement."""
from native18 import *
import io
from step_audit import inspect_steps

def fit(g,pts,u):
    N=grid(g,pts)
    a=(N@u.transpose(1,0,2).reshape(len(g['x']),-1)).reshape(len(pts),len(u),3).transpose(1,0,2)
    z=a+pts+OFS
    X=pts-pts.mean(0)
    Y=z-z.mean(1,keepdims=True)
    U,s,V=np.linalg.svd(Y.transpose(0,2,1)@X)
    U[:,:,2]*=np.linalg.det(U@V)[:,None]
    rot=U@V
    err=np.linalg.norm(Y-X@rot.transpose(0,2,1),axis=-1)
    return rot,dict(peak=err.max(),rms=(np.mean(err**2,1)**.5).max())
def integrals(cm,R):
    yaw=np.unwrap(np.arctan2(R[:,2,0],R[:,0,0]))
    roll=np.unwrap(np.arctan2(R[:,2,1],R[:,1,1]))
    pitch=np.arcsin(R[:,1,0].clip(-1,1))
    a=(yaw[1:]+yaw[:-1])*.5
    dx,dz=np.diff(cm[:,[0,2]],axis=0).T
    xx=dx*np.cos(a)+dz*np.sin(a);zz=dz*np.cos(a)-dx*np.sin(a)
    np.testing.assert_allclose(np.hypot(dx,dz),np.hypot(xx,zz),atol=2.e-12)
    def acc(v):return np.r_[0,np.cumsum(v)]
    return np.degrees(yaw),np.degrees(roll),np.degrees(pitch),np.c_[cm[:,0],cm[:,2],acc(xx),acc(zz),acc(abs(xx)),acc(abs(zz))]
def window(b,yaw,T,i,j):
    a,b1=i*T,j*T
    v=b[a:b1+1]
    assert len(v)==T*(j-i)+1
    delta=np.diff(v[::T],axis=0)
    ave=delta.mean(0)
    x,z,xx,zz,ax,az=ave
    yawdist=yaw[b1]-yaw[a]
    def eff(x,a):return abs(x)/max(1.e-12,a)
    def vec(a,b):return np.degrees(np.arctan2(b,a))
    norm=np.hypot(x,z)
    epos=delta[:,:2]@[x,z]/max(1.e-12,norm)
    total=np.sum(np.hypot(*np.diff(v[:,:2],axis=0).T))
    return dict(X=x,Z=z,bx=xx,bz=zz,raw_path=total/(j-i),absX=ax,absZ=az,
        effX=eff(xx,ax),effZ=eff(zz,az),world_angle=vec(x,z),body_angle=vec(xx,zz),
        angle_error=abs((vec(x,z)-vec(xx,zz)+180)%360-180),yaw_delta=yawdist,
        heading_max=abs(yaw[a:b1+1]).max(),net=np.hypot(xx,zz),speed=1000*norm/T,
        n_positive=int((epos>0).sum()),min_along=epos.min(),swing_Z=np.ptp((v[:,3]-np.linspace(v[0,3],v[-1,3],len(v)))),
        nX=int((delta[:,2]>0).sum()),nZ=int((delta[:,3]*zz>0).sum()),
        cycles=delta[:,:4],angles=vec(delta[:,2],delta[:,3]),periods=int(j-i),Sx=x*(j-i),Sz=z*(j-i))
def flags(t,metrics):
    tests=dict(positive=metrics['jac_min']>0,material=metrics['dense_min']>.5 and metrics['dense_max']<1.60,
        rigid=metrics['rigid_rms']<.15 and metrics['rigid_peak']<.50 and metrics['dilation']<.10,
        floor=metrics['bottom']>-.25 and metrics['gap0']>0,upright=metrics['up_min']>0 and metrics['battery_up']>0,
        tilt=metrics['roll']<=12,vertical=metrics['pitch']<45,balance=abs(metrics['balance'])<.05,
        mean=.70<metrics['meanN']<1.30,flight=metrics['flight_ms']<=3,impact=metrics['peak']<=9)
    old=dict(peak=metrics['peak']<=3,rise=metrics['rise']<=2,flight=metrics['flight_ms']==0,
          mean=.8<metrics['meanN']<1.2,weak=metrics['weak_ms']<7)
    return [k for k,v in tests.items() if not v],[k for k,v in old.items() if not v]
def kind(r,m):
    if m['fail']:return 'outside_screen'
    if r['net']<.015:return 'oscillation' if r['raw_path']>.12 else 'stalled'
    if r['heading_max']>15 or abs(r['yaw_delta'])>10 or r['angle_error']>12:return 'turning'
    if r['n_positive']<r['periods']:return 'inconsistent'
    if abs(r['bz'])>=2*abs(r['bx']) and r['effZ']>=.25 and r['nZ']==r['periods'] and abs(r['Z'])>=1.5*abs(r['X']):return 'lateral'
    if r['bx']>0 and abs(r['bz'])<.3*r['bx']:return 'forward'
    if r['bx']<0 and abs(r['bz'])<.3*abs(r['bx']):return 'reverse'
    return 'diagonal'
def longest(a):
    d=np.diff(np.r_[False,a,False].astype(int))
    return int(max(np.flatnonzero(d<0)-np.flatnonzero(d>0),default=0))
def loadlog(n):
    w=JOB/n;spec=read(INDEX/(n+'.json'));r=read(w/'exit.json')
    assert r['java_sha']==spec['java_sha'] and r['log_sha']==sha(w/'batch.log')
    raw=(w/'batch.log').read_bytes().decode('gb18030',errors='replace').splitlines()
    return w,spec,r,raw
def validate_substeps(found,last):
    """Independently test the accepted increment, retry counter and displayed
    timestamp of every step. Repeated 5-digit printed times need not mean
    repeated physical time. Allow only the exactly logged quarter cascade."""
    if len(found)<2:return {}
    steps=np.array([r['step'] for r in found])
    tau=np.array([r['t_ms'] for r in found])
    dt=np.array([r['dt_ms'] for r in found])
    retries=np.diff([0]+[r['nlfail'] for r in found])
    if not np.array_equal(steps,np.arange(1,len(found)+1)):return {}
    if any(r['tfail'] for r in found) or not np.isfinite(tau).all():return {}
    if not np.all((retries>=0)&(retries<=3)):return {}
    # 1, 1/4, 1/16 and 1/64 ms all have exact decimal and binary representations.
    if not np.array_equal(dt,4.**(-retries)):return {}
    exact=np.cumsum(dt)
    err=abs(tau-exact)
    tolerance=0.5*10.**(np.floor(np.log10(exact))-4)
    if not (np.all(np.diff(tau)>=0) and np.all(np.diff(exact)>0) and
            np.all(err<=tolerance+1e-8) and exact[-2]<last<=exact[-1]<=last+1):return {}
    return dict(method='quarter_cascade_counter_crosscheck',max_display_error_ms=err.max(),
        exact_final_ms=exact[-1],rounded_rows=int((err>1.e-8).sum()),
        repeated_printed_times=int((np.diff(tau)==0).sum()),strictly_increasing_reconstructed=True,
        dt_counts_ms={str(t):int((dt==t).sum()) for t in np.unique(dt)})

def recovery(raw,strict,last):
    # A successful run can have extra accepted BDF substeps at a nonlinear
    # retry. Record them separately; never describe it as a constant-step run.
    import step_audit as a
    import unicodedata
    ev=strict['evidence']
    if ev.get('missing_or_ambiguous') or not ev.get('first_header'):return {}
    found=[];cols=None
    for i,line in enumerate(raw):
        if line.lstrip().startswith('M17 SOLVED '):break
        if len(line)>2048:continue
        txt=unicodedata.normalize('NFKC',line).strip().replace('|',' ')
        header=a._header(txt)
        if header:cols=header;continue
        f=txt.split()
        if not cols or len(f)<9 or not f[0].isdigit() or int(f[0])==0:continue
        try:q=a._record(f,cols,i+1)
        except (ValueError,IndexError):continue
        found.append(q)
    if len(found)!=ev['records'] or not found:return {}
    times=np.array([x['t_ms'] for x in found])
    dt=np.array([x['dt_ms'] for x in found])
    if not (abs(times[-1]-last)<=1.01 and times[-1]>=last-.005 and np.all(np.diff(times)>=0)
        and dt.min()>0 and dt.max()<=1.00001):return {}
    notes={}
    if np.any(np.diff(times)==0) or np.any(dt<.25):
        notes=validate_substeps(found,last)
        if not notes:return {}
    elif np.max(abs(np.diff(np.r_[0.,times])-dt))>=.011:
        # At t >= 1 second, COMSOL's five significant digits of time are
        # printed in increments of 0.1 ms. Compare *each* timestamp to the
        # exact step sum, only for the unambiguous quarter-ms log format.
        if not np.all(np.isin(dt,[.25,1.])):return {}
        exact=np.cumsum(dt)
        err=abs(times-exact)
        if not (last<=exact[-1]<=last+1 and np.all(err<=np.where(exact>=1000,.05,.005)+1.e-8)):return {}
        notes=dict(method='quarter_ms_cumulative',max_display_error_ms=err.max(),
            exact_final_ms=exact[-1],rounded_rows=int((err>1.e-8).sum()),
            first_rounded_step=int(np.flatnonzero(err>1.e-8)[0])+1)
    return dict(**notes,final_ms=times[-1],count=len(times),min_step_ms=dt.min(),substeps=int((dt<.99999).sum()),
                times_ms=times[dt<.99999],tfail=found[-1]['tfail'],nlfail=found[-1]['nlfail'])
def audit(n,force=False):
    out=MET/(n+'.json')
    if out.exists() and not force:return read(out)
    w,meta,log,raw=loadlog(n)
    spec=meta['spec'];T=spec['rig']['T'];last=spec['end_ms'];ct=last+1
    ok=any(s.startswith('M17 DONE ') for s in raw)
    steps=inspect_steps(raw,last)
    extra=False
    if not steps['ok'] and steps['evidence']['records']==last+1:
        steps=inspect_steps(raw,last+1);extra=steps['ok']
    status=dict(name=n,level=spec['level'],root=spec['root'],rig=spec['rig'],timing=log,extra=extra,
                observed_steps=steps['evidence']['records'],step_check=steps['reason'],solved=False)
    status['strict_internal_steps']=steps['ok']
    status['recovery']=recovery(raw,steps,last) if not steps['ok'] and ok else {}
    if not ok or log['rc'] or not (steps['ok'] or status['recovery']):
        status['fail']=['completion' if not ok or log['rc'] else 'step_audit']
        put(out,status);print('incomplete',n,status['fail'],status['observed_steps'],flush=True)
        return status
    assert meta['mesh_sha']==sha(w/'input.npz')
    g=load(w/'input.npz')
    def get(k):
        key='M17 '+k+' '
        a=np.array([np.fromstring(s[len(key):],sep=' ') for s in raw if s.startswith(key)])
        assert np.isfinite(a).all()
        return a
    t=get('DATA');mag=get('MAG');nodes=get('NODE')
    assert t.shape==(ct,22) and mag.shape==(ct,14) and nodes.shape==(ct,1+3*len(g['x']))
    np.testing.assert_allclose(get('START'),[[.001,last*.001]],rtol=0,atol=1e-9)
    np.testing.assert_allclose(get('INPUTM')[:,1:],np.c_[g['theta'],g['M']],rtol=0,atol=1.e-7)
    np.testing.assert_array_equal(get('MESH'),[[len(g['x']),len(g['e'])]])
    np.testing.assert_allclose(get('IMPORT'),np.c_[np.arange(10),g['tb'].sum(0),np.zeros(10)],atol=1.e-8,rtol=0)
    for q in (t,mag):np.testing.assert_allclose(q[:,0],np.arange(ct)/1000,rtol=0,atol=1.e-8)
    np.testing.assert_array_equal(nodes[:,0],np.arange(ct))
    assert abs(mag[:,-1]).max()<1.e-15
    u=nodes[:,1:].reshape(ct,3,-1).transpose(0,2,1)*1.e-6
    cm=1000*t[:,2:5]/t[:,1,None]
    err=abs(g['mass']/g['mass'].sum()@(g['x']+u)-cm).max()
    assert err<1.e-6 and abs(u[0]).max()==0 and abs(t[:,1]*1e6-g['mass'].sum()).max()<.01
    phase=np.array(meta['meta']['volume'])
    np.testing.assert_allclose(t[0,5:7],phase[1:3]@g['M']*1.e-9,atol=1.e-7,rtol=0)
    dil=abs(t[:,12:14]*1.e9/phase[3:]-1.).max()
    pcb,pr=fit(g,g['pcb'],u);batt,br=fit(g,g['battery'],u)
    yaw,roll,pitch,b=integrals(cm,pcb)
    assert abs(yaw[0])+abs(roll[0])<1e-6
    weight=np.where(gc[None],gp[:,None,:],1-gp[:,None,:])
    grad=N[:,:,None]/weight*(2*gc[None]-1)/g['step']
    pos=N@g['x'][g['e']]
    idx=np.floor((pos-sh.LO-OFS)*2/g['step']).astype(int)
    wgt=g['tb'][np.ravel_multi_index(idx.transpose(2,0,1),2*g['size'])]
    dense=wgt[:,:,:5].sum(2)>=.01
    minJ=[];minY=[]
    if (w/'surface.npz').exists():surface=load(w/'surface.npz')['points']
    else:
        pose,f=historic(spec['root']);assert hasharray(f[0])==spec['hashes'][0]
        surface=sh.edge(f[0])
    shell=grid(g,surface)
    for k in range(len(u)):
        x=g['x']+u[k]
        F=np.einsum('eis,qit->eqst',x[g['e']],grad,optimize=True)
        j=np.linalg.det(F)
        minJ.append([j.min(),j[dense].min(),j[dense].max()])
        minY.append((shell@x[:,1]).min())
    jj=np.array(minJ);W=t[:,1]*9.81;R=t[:,7]/W
    start=2*T;N0=R[start:];rise=np.zeros(ct)
    for j in range(1,7):rise[j:]=np.maximum(rise[j:],R[j:]-R[:-j])
    def avg(x):return (x[start:-1]+x[start+1:]).mean()*.5
    vy=t[:,15]/t[:,1]
    balance=avg(R)-1-(vy[-1]-vy[start])/(9.81*.001*(last-start))+avg(mag[:,2]+mag[:,5])/W[start:].mean()
    status.update(solved=True,cm_error=err,jac_min=jj[:,0].min(),dense_min=jj[:,1].min(),dense_max=jj[:,2].max(),
        roll=abs(roll).max(),pitch=abs(pitch).max(),yaw=abs(yaw).max(),up_min=pcb[:,1,1].min(),battery_up=batt[:,1,1].min(),
        bottom=min(minY),gap0=minY[0],rigid_rms=max(pr['rms'],br['rms']),rigid_peak=max(pr['peak'],br['peak']),dilation=dil,
        balance=balance,meanN=avg(R),minN=N0.min(),peak=N0.max(),peak_ms=int(N0.argmax()+start),pre_peak=R[:start].max(),
        flight_ms=longest(N0<1.e-8),weak_ms=longest(N0<.05),rise=rise[start:].max(),preload=cm[start]-cm[0],
        early=window(b,yaw,T,2,4),full=window(b,yaw,T,2,last//T),score=window(b,yaw,T,2 if last//T==4 else 4,last//T))
    status['fail'],status['old_warnings']=flags(t,status)
    for item in ('early','full','score'):status[item]['mode']=kind(status[item],status)
    trace=TRACE/(n+'.csv')
    buf=io.StringIO()
    np.savetxt(buf,np.c_[np.arange(ct),cm,b[:,2:],yaw,roll,pitch,pcb[:,1,1],R,minY,jj,mag[:,1]+mag[:,4],mag[:,3]+mag[:,6]],
        delimiter=',',fmt='%.12g',header='ms,X,Y,Z,bx,bz,absX,absZ,yaw,roll,pitch,up,N_by_W,floor,Jmin,Jmatmin,Jmatmax,FmagX,FmagZ',comments='')
    write(trace,buf.getvalue());status['trace_sha']=sha(trace)
    pack(w/'motion.npz',u=nodes[:,1:].astype(np.int32),cm=cm,pcb=pcb,mag=mag,trace=t)
    put(out,status)
    print(stamp(),n,status['score']['mode'],*[round(status['score'][k],6) for k in ['X','Z','bx','bz','effZ']],status['fail'],flush=True)
    return status
if __name__=='__main__':
    assert __debug__
    for name in sys.argv[1:]:audit(name,True)
