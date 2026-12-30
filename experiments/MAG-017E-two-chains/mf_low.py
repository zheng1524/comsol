"""Two-turn, 1 ms coarse screen only. Run only after A. Each alias has its own one-use reservation."""
from mf_mesh import *
from screen_monitor import active,exclusive
from step_audit import inspect_steps
from endpoint_e import observe
from helpers.tilt_pullback import tilt
import subprocess as sp,psutil
def paired(name):
    return np.genfromtxt(S/'traces'/(name+'.csv'),names=True,delimiter=',')[:601]
def nodes(g,u,what):
    p=g[what+'_markers_mm'];csr=coarse().transfer(g,p)
    return p,(csr@(g['x']+u).transpose(1,0,2).reshape(len(g['x']),-1)).reshape(len(p),len(u),3).transpose(1,0,2)
def pose(g,u,label):
    p,q=nodes(g,u,label);x=p-p.mean(0);y=q-q.mean(1,keepdims=True)
    U,_,V=np.linalg.svd(y.transpose(0,2,1)@x)
    U[:,:,2]*=np.linalg.det(U@V)[:,None]
    A=U@V
    err=np.linalg.norm(y-x@A.transpose(0,2,1),axis=-1)
    return dict(rms=float(np.max(np.mean(err**2,axis=1)**.5)),peak=float(err.max())),A
def audit_low(name):
    w=MF/'low'/name;p=F/'low'/name
    token=load_json(w/'reserved.json');obs=load_json(w/'observed.json')
    assert obs['exit_code']==0 and obs['done_marker'] and obs['cores']==[8] and obs['version_61']
    h=load_json(F/'inputs'/(name+'.json'))
    for path,key in [('mesh.npz','mesh_sha'),('Robot17.java','java_sha')]:
        assert sha_file(w/path)==h[key]==token[key]
    assert h['key']==token['key']==m.restore(name)[2]['key']
    with np.load(w/'mesh.npz') as z:g=dict(z)
    raw=(w/'batch.log').read_bytes().decode('gb18030',errors='replace').splitlines()
    parts=[s.split(' ',2)[1:] for s in raw if s.startswith('M17 ')]
    assert [a for a,b in parts if a in ('START','SOLVED','DONE')]==['START','SOLVED','DONE']
    def data(k):
        out=np.array([np.fromstring(b,sep=' ') for a,b in parts if a==k])
        assert np.isfinite(out).all()
        return out
    t=data('DATA');mag=data('MAG');n=data('NODE')
    assert t.shape==(601,22) and mag.shape==(601,14) and n.shape==(601,1+3*len(g['x']))
    np.testing.assert_array_equal(n[:,0],np.arange(601))
    for z in [t,mag]:np.testing.assert_allclose(z[:,0],np.arange(601)/1000,atol=1e-8,rtol=0)
    np.testing.assert_allclose(data('START'),[[.001,.600]],rtol=0,atol=1e-10)
    np.testing.assert_array_equal(data('MESH'),[[len(g['x']),len(g['e'])]])
    np.testing.assert_allclose(data('INPUTM')[:,1:],np.c_[np.deg2rad(h['angles_deg']),g['M']],atol=1.e-7,rtol=0)
    tb=data('IMPORT')
    np.testing.assert_allclose(tb,np.c_[np.arange(10),g['tb'].sum(0),np.zeros(10)],atol=1.e-8,rtol=0)
    steps=inspect_steps(raw,600)
    if not steps['ok']:
        assert steps['first_issue']['kind']=='incomplete_or_extra_step_count' and steps['evidence']['records']==601
        steps=inspect_steps(raw,601)
        assert steps['ok']
        steps.update(scored_end_ms=600,notice='EXTRA_INTERNAL_STEP_AFTER_WINDOW')
    u=n[:,1:].reshape(601,3,-1).transpose(0,2,1)*1e-6
    cm=1000*t[:,2:5]/t[:,1,None]
    error=abs((g['mass']/g['mass'].sum())@(g['x']+u)-cm).max()
    assert error<1e-6 and abs(u[0]).max()==0
    assert np.max(abs(t[:,1]*1e6-g['mass'].sum()))<.01
    np.testing.assert_allclose(t[0,5:7],np.array(h['phases'][1:3])@g['M']*1e-9,atol=1.e-7,rtol=0)
    assert abs(mag[:,-1]).max()<1.e-15
    dil=np.max(abs(t[:,12:14]*1e9/h['phases'][3:5]-1),axis=0)
    pcb,A=pose(g,u,'pcb');battery,_=pose(g,u,'battery')
    roll=np.degrees(np.unwrap(np.arctan2(A[:,2,1],A[:,1,1])))
    assert abs(roll[0])<1.e-6
    dense=g['gauss'][:,:,:5].sum(2)>=.01
    jac=[];minimum=[];c=coarse()
    shell=c.transfer(g,g['shell_markers_mm'])
    for z in (g['x']+u):
        M=np.einsum('eis,qit->eqst',z[g['e']],c.B,optimize=True)
        J=np.linalg.det(M)
        jac.append([J.min(),J[dense].min(),J[dense].max()])
        minimum.append((shell@z[:,1]).min())
    jac=np.array(jac);W=t[:,1]*9.81;r=t[:,7]/W
    cp=np.divide(t[:,9]*1e3,t[:,7],out=np.full(len(t),np.nan),where=r>.01)
    share=np.divide(t[:,8],t[:,7],out=np.full(len(t),np.nan),where=r>.01)
    rise=np.zeros(len(t));jump=np.zeros(len(t))
    for j in range(1,7):
        rise[j:]=np.maximum(rise[j:],r[j:]-r[:-j])
        good=(np.minimum(r[j:],r[:-j])>=.1)&(np.maximum(r[j:],r[:-j])>=2.)
        jump[j:]=np.maximum(jump[j:],np.where(good,abs(cp[j:]-cp[:-j]),0.))
    d=slice(300,None);peak=300+int(r[d].argmax())
    def avg(s):return (s[300:-1]+s[301:]).mean()*.5
    vy=t[:,15]/t[:,1]
    balance=avg(r)-1-(vy[-1]-vy[300])/(9.81*.300)+avg(mag[:,2]+mag[:,5])/W[d].mean()
    dx=np.diff(cm[300::150,0]);S2=cm[-1,0]-cm[300,0]
    assert abs(sum(dx)-S2)<1.e-8
    dr=abs(cm[d,2]-cm[300,2]).max()
    shift=roll[abs(roll).argmax()]
    tests=dict(positive_jacobian=jac[:,0].min()>0,material=jac[:,1].min()>.5 and jac[:,2].max()<1.6,
        rigid=max(pcb['rms'],battery['rms'])<.15 and max(pcb['peak'],battery['peak'])<.5 and dil.max()<.10,
        floor=min(minimum)>-.25 and minimum[0]>0,upright=np.min(A[:,1,1])>0,roll=abs(shift)<=12,side=dr<=2,
        peak=max(r[270:])<=3,rise=max(rise[270:])<=2,transfer=max(jump[270:])<=40,no_flight=min(r[270:])>1e-8,
        no_weak=np.min(np.lib.stride_tricks.sliding_window_view(r[264:],7).max(1))>=.05,
        balance=abs(balance)<=.05,mean=.8<avg(r)<1.2)
    frames=np.column_stack((np.arange(601),cm,cm[:,0]-cm[300,0],roll,A[:,1,1],r,cp,share,rise,jump,minimum,t[:,10],mag[:,1]+mag[:,4]))
    buf=io.StringIO()
    np.savetxt(buf,frames,delimiter=',',fmt='%.12g',header='ms,X_mm,Y_mm,Z_mm,dx_since_300_mm,roll_deg,up_cos,N_over_W,cop_ref_mm,low_share,positive_rise_W,loaded_transfer_mm,min_y_mm,friction_x_N,magnetic_x_N',comments='')
    write_text(p/'trace.csv',buf.getvalue().replace('nan',''))
    high=paired(name) if name in CASES else None
    comparison={}
    if high is not None:
        peak_h=300+int(np.argmax(high['N_over_W'][d]))
        distance=abs((peak_h-peak+75)%150-75)
        hr=high['roll_deg'][abs(high['roll_deg']).argmax()]
        hd=np.diff(high['X_mm'][300::150])
        share_error=float(np.sqrt(np.mean((share[d]-high['low_share'][d])**2))) if min(r[d])>.01 else 1.
        comparison=dict(S2_high=hd.sum(),cycle_high=hd,phase_distance_ms=distance,peak_ms_high=peak_h,
             support_share_rms=share_error,roll_high=hr,roll_same_sign=hr*shift>0,same_motion=bool(np.all(dx*hd>0)),
             peak_phase_ok=distance<=race()['low_gates']['peak_phase_tolerance_ms'],
             support_mode_ok=share_error<=race()['low_gates']['low_side_share_rms_limit'])
    end=time.time()
    elapsed=end-token['preparation']+h['mapping_s']
    audit=dict(name=name,created=now(),key=h['key'],input_sha=sha_file(F/'inputs'/(name+'.json')),
       log_sha=sha_file(w/'batch.log'),duration_s=elapsed,solve_s=obs['solve_s'],compile_s=token['compile_s'],
       cores=obs['cores'],steps=steps,frames=len(t),dx=dx,S2_mm=S2,peak_bw=r[peak],peak_ms=peak,
       roll_signed=shift,roll_ms=abs(roll).argmax(),roll_deg=abs(shift),side_mm=dr,rise_bw=rise[d].max(),
       max_high_transfer_mm=jump[d].max(),min_floor_mm=min(minimum),support_residual=balance,summary_checks=tests,
       min_J=jac[:,0].min(),min_dense_J=jac[:,1].min(),max_dense_J=jac[:,2].max(),cm_error_mm=error,
       pcb=pcb,battery=battery,rigid_dilation=dil,comparison=comparison,under_time=elapsed<=race()['max_low_total_s'])
    audit['continue_ok']=bool(all(tests.values()) and audit['under_time'] and
        all(comparison[k] for k in ['roll_same_sign','same_motion','peak_phase_ok','support_mode_ok'] if comparison))
    dump(p/'audit.json',audit)
    print(now(),'coarse audited',name,'S2',S2,'cycles',dx,'roll',shift,'peak',r[peak],peak,
          'time',elapsed,'continue',audit['continue_ok'],'checks',[k for k,v in tests.items() if not v],comparison,flush=True)
    return audit
def run_low(name):
    check_core();enough(600)
    assert not active() and psutil.virtual_memory().available>1.35*2**30 and shutil.disk_usage(L).free>1.6*2**30
    assert len(psutil.Process().cpu_affinity())>=8 and race()['cores']==8
    src=MF/'prepared'/name
    if not src.exists():prepare(name)
    meta=load_json(F/'inputs'/(name+'.json'))
    w=MF/'low'/name;w.mkdir(exist_ok=False,parents=True)
    start=time.time()
    for f,k in [('Robot17.java','java_sha'),('mesh.npz','mesh_sha')]:
        shutil.copyfile(src/f,w/f);assert sha_file(w/f)==meta[k]
    home=Path(os.environ['COMSOL_ROOT'])/'bin'/'win64'
    env=os.environ.copy()
    for k in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS','MKL_DYNAMIC','OMP_THREAD_LIMIT','KMP_AFFINITY'):env.pop(k,None)
    env.update(TEMP=str(w),TMP=str(w))
    begin=time.time()
    with (w/'compile.log').open('xb') as f:
        sp.run([str(home/'comsolcompile.exe'),'Robot17.java'],cwd=w,stdout=f,stderr=sp.STDOUT,env=env,
             creationflags=sp.CREATE_NO_WINDOW,check=True)
    assert (w/'Robot17.class').is_file() and not active()
    t=time.time();enough(580)
    dump(w/'reserved.json',dict(start=t,preparation=start,name=name,key=meta['key'],compile_s=t-begin,
         java_sha=meta['java_sha'],mesh_sha=meta['mesh_sha'],protocol=sha_file(F/'protocol.json')),True)
    print(now(),'new low only',name,flush=True)
    with (w/'batch.log').open('xb') as f:
        cp=sp.Popen([str(home/'comsolbatch.exe'),'-np','8','-inputfile','Robot17.class','-outputfile','low.mph'],
            cwd=w,env=env,creationflags=sp.CREATE_NO_WINDOW,stdout=f,stderr=sp.STDOUT)
        dump(w/'pid.json',dict(pid=cp.pid,epoch=t),True)
        observe(cp,w,now(),t)
    assert cp.returncode==0
    return audit_low(name)
def validate_low():
    assert not (F/'B.json').exists()
    assert load_json(F/'A.json')['passed']
    data={};result=dict(start=now(),passed=False,samples=[])
    for name in CASES:
        path=F/'low'/name/'audit.json'
        if path.exists():
            a=load_json(path);assert a['log_sha']==sha_file(MF/'low'/name/'batch.log')
        else:
            if time.time()+600>=race()['stop_epoch']:
                result.update(stop='remaining_time');break
            a=run_low(name)
        data[name]=a
        result['samples'].append(name)
        if not a['continue_ok']:
            result.update(stop='anchor_or_pair_failed',case=name)
            break
        if name in ('G_P_004','G_P_005'):
            dS=a['S2_mm']-data['G0']['S2_mm']
            hi=(score(name)-score('G0'))[2]
            if dS*hi<=0:
                result.update(stop='reversed_calibration',case=name);break
        if name=='G_P_005':
            lo=np.array([data[n]['S2_mm']-data['G0']['S2_mm'] for n in CAL[3:]])
            hf=np.array([(score(n)-score('G0'))[2] for n in CAL[3:]])
            k=fit(lo,hf)
            assert k>0
            result.update(k=k,low_calibration=lo,full_calibration=hf)
            if not (F/'B_fit.json').exists():dump(F/'B_fit.json',dict(at=now(),k=k,lo=lo,hf=hf),True)
    if all(n in data and data[n]['continue_ok'] for n in HOLD):
        x=[data[n]['S2_mm']-data['G0']['S2_mm'] for n in HOLD]
        y=[(score(n)-score('G0'))[2] for n in HOLD]
        pred=np.array(x)*result['k'];ratio=abs(pred-y)/np.maximum(1e-5,abs(np.array(y)))
        passed=bool(np.all(pred*y>0) and max(ratio)<=.30 and (x[1]-x[0])*(y[1]-y[0])>0)
        result.update(passed=passed,holdout_S2_change=x,holdout_true_S6_change=y,holdout_predicted_S6_change=pred,
                       error=ratio,stop='verified_locally' if passed else 'transfer_validation_failed')
    result.update(end=now(),new_low=len(list((MF/'low').glob('*/reserved.json'))))
    dump(F/'B.json',result,True)
    print(now(),result)
if __name__=='__main__':
    with exclusive(MF/'gate.lock'),exclusive(L/'trial.lock'):
        if len(sys.argv)==2 and sys.argv[1]=='run':validate_low()
        elif len(sys.argv)==3 and sys.argv[1]=='audit':audit_low(sys.argv[2])
        else:raise ValueError('run or audit NAME')
