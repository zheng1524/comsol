"""One independent low-resolution experiment, not a fixed-jig design.
Reuse the archived G0 mesh. No overrides to the main solver or its acceptance tests.
"""
from mf_low import *
import io
from paths_e import *
from mf_mesh import MF,F,replaceonce,coarse,m
from screen_monitor import active,exclusive
from step_audit import inspect_steps
from endpoint_e import observe
W=L/'source_motion'
OUT=S/'source_motion'
SRC=MF/'prepared'/'G0'
# Same command phase at every switch. Position continuous, never jumps.
SPEED=[0.,4.1,0.,15.,0.,37.4,0.]
MS=300*(1+len(SPEED))
N=MS+1
def command(t_ms):
    return 50+sum(v*np.clip(t_ms-300*(i+1),0,300)/1000 for i,v in enumerate(SPEED))
def updated(original):
    text=original.decode('ascii')
    move='0.050000000000000003'+''.join('+%.9f*min(0.3,max(0,t/1[s]-%.3f))'%(v/1000,.3*(i+1)) for i,v in enumerate(SPEED) if v)
    text=replaceonce(text,'v("rr180","x/1[m]+u-(0.050000000000000003)");',
          'v("srcxE","'+move+'"); v("rr180","x/1[m]+u-srcxE");')
    text=replaceonce(text,' 280 3840 0.001 0.600 ',' 280 3840 0.001 %.3f '%(MS/1000))
    text=replaceonce(text,'"if(rad18<=0.025,1,0)");','"if(rad18<=0.025,1,0)","massD*srcxE");')
    assert len(text.splitlines())==len(original.splitlines())
    assert sum(a!=b for a,b in zip(text.splitlines(),original.decode('ascii').splitlines()))==3
    assert 'v("cy10","t/0.150[s]")' in text and 'v("ph18","2*pi*max(0,cy10-2)+pi/2")' in text
    assert 'v("ms180","-cos(ph18)")' in text and 'v("ms181","sin(ph18)")' in text
    assert 'v("rad18","sqrt(rr180^2+rr181^2+rr182^2)")' in text
    return text.encode('ascii'),move
def preflight(make=False):
    check_core()
    info=load_json(F/'inputs'/'G0.json')
    java=(SRC/'Robot17.java').read_bytes()
    assert info['java_sha']==sha_file(SRC/'Robot17.java')
    assert info['mesh_sha']==sha_file(SRC/'mesh.npz')
    assert info['key']==m.restore('G0')[2]['key']
    with np.load(SRC/'mesh.npz') as z:g=dict(z)
    assert g['x'].shape==(448,3) and g['e'].shape==(280,8)
    assert abs(g['mass'].sum()-17682.8)<.01
    raw,move=updated(java)
    if make:
        W.mkdir(exist_ok=False)
        (W/'Robot17.java').write_bytes(raw)
        shutil.copyfile(SRC/'mesh.npz',W/'mesh.npz')
        rec=dict(at=now(),max_low_launches=1,high_launches=0,name='G0',end_ms=MS,dt_ms=1,
             block_ms=300,preload_ms=300,source_velocity_mm_s=SPEED,
             source_boundaries_x_mm=command(np.arange(300,N,300)),source_expression_m=move,
             source_yz_mm=[-95,0],rpm=400,cores=8,mesh_sha=info['mesh_sha'],parent_key=info['key'],
             base_java_sha=info['java_sha'],java_sha=sha_file(W/'Robot17.java'),canonical=False,
             note='One continuous exploratory path. No trial ranking, no changes to 017E. Moving-field work is not computed.',
             diagnostics='Compare signed robot velocity and source to robot gap drift. For each moving block report dx/dt, dx/source_dx, change vs adjacent holds, both complete turns, plus third-quarter retreat. Full following needs forward motion with no secular gap growth, not just a less negative velocity.',
             reference='Reproduce first 600 ms against the G0 coarse fixed run. Check a posteriori COM and source motion from exported weighted coordinate.')
        dump(OUT/'protocol.json',rec,True)
    rec=load_json(OUT/'protocol.json')
    assert raw==(W/'Robot17.java').read_bytes() and rec['java_sha']==sha_file(W/'Robot17.java')
    assert rec['mesh_sha']==info['mesh_sha']==sha_file(W/'mesh.npz')
    assert rec['source_velocity_mm_s']==SPEED and rec['end_ms']==MS and rec['source_expression_m']==move
    print(now(),rec['source_boundaries_x_mm'],move,flush=True)
    return info,g,rec
def run():
    meta,_,rec=preflight()
    assert not active() and not (W/'reserved.json').exists() and not (W/'batch.log').exists()
    assert len(psutil.Process().cpu_affinity())>=8 and psutil.virtual_memory().available>1.35*2**30 and shutil.disk_usage(W).free>1.65*2**30
    home=Path(os.environ['COMSOL_ROOT'])/'bin'/'win64'
    env=os.environ.copy()
    for k in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS','MKL_DYNAMIC','OMP_THREAD_LIMIT','KMP_AFFINITY'):env.pop(k,None)
    env.update(TEMP=str(W),TMP=str(W))
    begin=time.time()
    with (W/'compile.log').open('xb') as f:
        sp.run([str(home/'comsolcompile.exe'),'Robot17.java'],cwd=W,stdout=f,stderr=sp.STDOUT,env=env,
             creationflags=sp.CREATE_NO_WINDOW,check=True)
    assert (W/'Robot17.class').is_file() and not active()
    t=time.time()
    dump(W/'reserved.json',dict(start=t,preparation=begin,name='G0',key=meta['key'],compile_s=t-begin,
         java_sha=rec['java_sha'],mesh_sha=rec['mesh_sha'],protocol=sha_file(OUT/'protocol.json')),True)
    print(now(),'independent G0 moving-source test',flush=True)
    with (W/'batch.log').open('xb') as f:
        cp=sp.Popen([str(home/'comsolbatch.exe'),'-np','8','-inputfile','Robot17.class','-outputfile','follow.mph'],
            cwd=W,env=env,creationflags=sp.CREATE_NO_WINDOW,stdout=f,stderr=sp.STDOUT)
        dump(W/'pid.json',dict(pid=cp.pid,epoch=t),True)
        observe(cp,W,now(),t)
    assert cp.returncode==0
    return audit()

def audit():
    h,g,rec=preflight()
    token=load_json(W/'reserved.json');obs=load_json(W/'observed.json')
    assert obs['exit_code']==0 and obs['done_marker'] and obs['cores']==[8] and obs['version_61']
    assert token['java_sha']==rec['java_sha'] and token['mesh_sha']==rec['mesh_sha']
    assert token['protocol']==sha_file(OUT/'protocol.json')
    raw=(W/'batch.log').read_bytes().decode('gb18030',errors='replace').splitlines()
    parts=[s.split(' ',2)[1:] for s in raw if s.startswith('M17 ')]
    assert [a for a,b in parts if a in ('START','SOLVED','DONE')]==['START','SOLVED','DONE']
    def data(k):
        out=np.array([np.fromstring(b,sep=' ') for a,b in parts if a==k])
        assert np.isfinite(out).all()
        return out
    t=data('DATA');mag=data('MAG');n=data('NODE')
    assert t.shape==(N,22) and mag.shape==(N,15) and n.shape==(N,1+3*len(g['x']))
    np.testing.assert_array_equal(n[:,0],np.arange(N))
    for z in [t,mag]:np.testing.assert_allclose(z[:,0],np.arange(N)/1000,atol=1e-8,rtol=0)
    np.testing.assert_allclose(data('START'),[[.001,MS*.001]],rtol=0,atol=1e-10)
    np.testing.assert_array_equal(data('MESH'),[[len(g['x']),len(g['e'])]])
    np.testing.assert_allclose(data('INPUTM')[:,1:],np.c_[np.deg2rad(h['angles_deg']),g['M']],atol=1.e-7,rtol=0)
    np.testing.assert_allclose(data('IMPORT'),np.c_[np.arange(10),g['tb'].sum(0),np.zeros(10)],atol=1.e-8,rtol=0)
    steps=inspect_steps(raw,MS)
    if not steps['ok']:
        assert steps['first_issue']['kind']=='incomplete_or_extra_step_count' and steps['evidence']['records']==N
        steps=inspect_steps(raw,N)
        assert steps['ok']
        steps.update(scored_end_ms=MS,notice='EXTRA_INTERNAL_STEP_AFTER_WINDOW')
    u=n[:,1:].reshape(N,3,-1).transpose(0,2,1)*1e-6
    cm=1000*t[:,2:5]/t[:,1,None]
    error=abs((g['mass']/g['mass'].sum())@(g['x']+u)-cm).max()
    assert error<1e-6 and abs(u[0]).max()==0 and abs(mag[:,-2]).max()<1.e-15
    assert np.max(abs(t[:,1]*1e6-g['mass'].sum()))<.01
    np.testing.assert_allclose(t[0,5:7],np.array(h['phases'][1:3])@g['M']*1e-9,atol=1.e-7,rtol=0)
    source_mm=1000*mag[:,-1]/t[:,1]
    source_error=np.max(abs(source_mm-command(np.arange(N))))
    assert source_error<1.e-6
    dil=np.max(abs(t[:,12:14]*1e9/h['phases'][3:5]-1),axis=0)
    pcb,A=pose(g,u,'pcb');battery,_=pose(g,u,'battery')
    roll=np.degrees(np.unwrap(np.arctan2(A[:,2,1],A[:,1,1])))
    assert abs(roll[0])<1.e-6
    dense=g['gauss'][:,:,:5].sum(2)>=.01
    jac=[];minimum=[];c=coarse()
    points=g['shell_markers_mm']
    shell=c.transfer(g,points)
    lo,hi=np.quantile(points[:,0],[.1,.9])
    ends=np.vstack([np.asarray(shell[v].mean(axis=0)).ravel() for v in [points[:,0]<=lo,points[:,0]>=hi]])
    tips=np.einsum('kn,tnj->tkj',ends,g['x']+u,optimize=True)
    for z in (g['x']+u):
        M=np.einsum('eis,qit->eqst',z[g['e']],c.B,optimize=True)
        J=np.linalg.det(M)
        jac.append([J.min(),J[dense].min(),J[dense].max()])
        minimum.append((shell@z[:,1]).min())
    jac=np.array(jac);weight=t[:,1]*9.81;r=t[:,7]/weight
    cp=np.divide(t[:,9]*1e3,t[:,7],out=np.full(len(t),np.nan),where=r>.01)
    share=np.divide(t[:,8],t[:,7],out=np.full(len(t),np.nan),where=r>.01)
    rise=np.zeros(N);jump=np.zeros(N)
    for j in range(1,7):
        rise[j:]=np.maximum(rise[j:],r[j:]-r[:-j])
        good=(np.minimum(r[j:],r[:-j])>=.1)&(np.maximum(r[j:],r[:-j])>=2.)
        jump[j:]=np.maximum(jump[j:],np.where(good,abs(cp[j:]-cp[:-j]),0.))
    d=slice(300,None);peak=300+int(r[d].argmax())
    def avg(s):return (s[300:-1]+s[301:]).mean()*.5
    vy=t[:,15]/t[:,1]
    balance=avg(r)-1-(vy[-1]-vy[300])/(9.81*(MS-300)*.001)+avg(mag[:,2]+mag[:,5])/weight[d].mean()
    x=cm[:,0];dr=abs(cm[d,2]-cm[300,2]).max()
    shift=roll[abs(roll).argmax()]
    fixed=np.genfromtxt(F/'low'/'G0'/'trace.csv',delimiter=',',names=True)
    check={k:abs(fixed[k]-val[:601]).max() for k,val in [('X_mm',x),('roll_deg',roll),('N_over_W',r)]}
    tests=dict(positive_jacobian=jac[:,0].min()>0,material=jac[:,1].min()>.5 and jac[:,2].max()<1.6,
        rigid=max(pcb['rms'],battery['rms'])<.15 and max(pcb['peak'],battery['peak'])<.5 and dil.max()<.10,
        floor=min(minimum)>-.25 and minimum[0]>0,upright=np.min(A[:,1,1])>0,roll=abs(shift)<=12,side=dr<=2,
        peak=max(r[270:])<=3,rise=max(rise[270:])<=2,transfer=max(jump[270:])<=40,no_flight=min(r[270:])>1e-8,
        no_weak=np.min(np.lib.stride_tricks.sliding_window_view(r[264:],7).max(1))>=.05,
        balance=abs(balance)<=.05,mean=.8<avg(r)<1.2,matched_prefix=max(check.values())<1e-5)
    frames=np.column_stack((np.arange(N),cm,x-x[300],source_mm,source_mm-x,tips[:,:,0],roll,A[:,1,1],r,cp,share,rise,jump,minimum,t[:,10],mag[:,1]+mag[:,4]))
    buf=io.StringIO()
    np.savetxt(buf,frames,delimiter=',',fmt='%.12g',header='ms,X_mm,Y_mm,Z_mm,dx_since_300_mm,source_mm,source_minus_X_mm,lowX_mm,highX_mm,roll_deg,up_cos,N_over_W,cop_ref_mm,low_share,positive_rise_W,loaded_transfer_mm,min_y_mm,friction_x_N,magnetic_x_N',comments='')
    write_text(OUT/'trace.csv',buf.getvalue().replace('nan',''))
    record=dict(at=now(),key=h['key'],input_sha=sha_file(OUT/'protocol.json'),log_sha=sha_file(W/'batch.log'),
         duration_s=time.time()-token['preparation'],solve_s=obs['solve_s'],compile_s=token['compile_s'],
         cores=obs['cores'],steps=steps,frames=N,total_after_preload_mm=x[-1]-x[300],first_two_mm=x[600]-x[300],
         max_source_error_mm=source_error,prefix_max_error=check,peak_bw=r[peak],peak_ms=peak,roll_signed=shift,
         roll_ms=abs(roll).argmax(),roll_deg=abs(shift),side_mm=dr,rise_bw=rise[d].max(),
         max_high_transfer_mm=jump[d].max(),min_floor_mm=min(minimum),support_residual=balance,checks=tests,
         min_J=jac[:,0].min(),min_dense_J=jac[:,1].min(),max_dense_J=jac[:,1].max(),cm_error_mm=error,
         pcb=pcb,battery=battery,rigid_dilation=dil)
    dump(OUT/'audit.json',record)
    print('checks',tests,check,flush=True)
    assert all(tests.values()),'review diagnostics'
    return summarize()

def summarize():
    assert all(load_json(OUT/'audit.json')['checks'].values())
    d=np.genfromtxt(OUT/'trace.csv',names=True,delimiter=',')
    assert len(d)==N
    np.testing.assert_allclose(d['source_mm'],command(d['ms']),rtol=0,atol=1.e-6)
    samples=[];blocks=[]
    x=d['X_mm']
    def section(a,b,v):
        q=slice(a,b+1);inc=np.diff(x[q]);sd=d['source_mm'][b]-d['source_mm'][a]
        dt=(b-a)/1000;dx=x[b]-x[a]
        assert abs(sd-v*dt)<1.e-6
        return dict(start_ms=a,end_ms=b,v_source_mm_s=v,source_dx_mm=sd,dx_mm=dx,v_robot_mm_s=dx/dt,
              ratio=(dx/sd if v else None),source_minus_robot_change_mm=sd-dx,
              gap_signed_start_mm=d['source_minus_X_mm'][a],gap_signed_end_mm=d['source_minus_X_mm'][b],
              gross_positive_mm=inc[inc>0].sum(),gross_back_mm=-inc[inc<0].sum(),
              peak_bw=max(d['N_over_W'][q]),max_abs_roll_deg=max(abs(d['roll_deg'][q])))
    for i,v in enumerate(SPEED):
        a=300*(i+1)
        blk=section(a,a+300,v)
        for j in range(2):
            b=a+150*j
            p=section(b,b+150,v)
            q=slice(b+75,b+113)
            for k in ['X_mm','lowX_mm','highX_mm']:
                p['q3_'+k]=d[k][b+112]-d[k][b+75]
            for k in ['magnetic_x_N','friction_x_N']:
                y=d[k][q]
                p['q3_'+k[:-1]+'mNs']=float((y[:-1]+y[1:]).sum()*.5)
            samples.append(p)
        blk.update(turn1_mm=samples[-2]['dx_mm'],turn2_mm=samples[-1]['dx_mm'])
        assert abs(blk['dx_mm']-blk['turn1_mm']-blk['turn2_mm'])<1e-8
        blocks.append(blk)
    for i,r in enumerate(blocks):
        if r['v_source_mm_s']:
            for j,key in [(-1,'prior'),(1,'next')]:
                r['delta_vs_'+key+'_hold_mm_s']=r['v_robot_mm_s']-blocks[i+j]['v_robot_mm_s']
            r['delta_vs_adjacent_mean_mm_s']=(r['delta_vs_prior_hold_mm_s']+r['delta_vs_next_hold_mm_s'])/2
        print('source, robot mm/s, change of signed offset mm',r['v_source_mm_s'],r['v_robot_mm_s'],r['source_minus_robot_change_mm'])
    csv_file(OUT/'blocks.csv',blocks);csv_file(OUT/'turns.csv',samples)
    assert abs(sum(v['dx_mm'] for v in blocks)-load_json(OUT/'audit.json')['total_after_preload_mm'])<1e-7
    return blocks
if __name__=='__main__':
    with exclusive(L/'trial.lock'):
        {'prepare':lambda:preflight(True),'check':preflight,'run':run,'audit':audit,'summary':summarize}[sys.argv[1]]()
