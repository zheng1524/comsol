"""One sealed design -> at most one real forward run. Durable reservation precedes COMSOL.
A returned batch may be audited offline from its original, hash-checked output.
"""
from paths_e import *
import subprocess as sp, shutil, re, psutil, traceback, tempfile
from screen_monitor import active,exclusive
from screen_batch import LOCAL,next_case,ROSTER
from build import build, geometry, validate_lattice
from timing import spec,rig_id,environment
from stability import policy_id
from audit_run import audit
from summarize import case,sweep,EVENT,WORK as WORK_COLS,CYCLE
from metrics_e import build_metrics
from step_audit import inspect_steps
def cap():
    return load_json(S/'budget.json')
def count():
    return len(list(JOBS.glob('*/reserved.json')))
def ok_budget():
    b=cap()
    assert count()<b['max_launches'] and time.time()+b['min_remaining_s']<=b['stop_epoch'],'limited study budget'
    assert time.time()>=b['start_epoch'] and b['cores']==8
def pinned(name):
    p=load_json(S/'plans'/(name+'.json'))
    assert name==p['name'] and name[0]==p['parent'][0] and name not in ROSTER
    assert p['fixture_id']==rig_id() and p['policy_id']==policy_id()
    assert p['key'] not in [x['key'] for x in ROSTER.values()]
    assert sha_file(get_run(p['parent'])/'batch.log')==p['parent_log_sha']
    assert load_json(get_run(p['parent'])/'status.json')['state']=='AUDITED'
    assert load_json(get_run(p['parent'])/'motion.json')['route']!='HOLD'
    assert load_json(get_run(p['parent'])/'manifest.json')['key']==p['parent_key']
    for k,f in [('design_sha',S/'design'/(name+'.json')),('patch_sha',S/'patches'/(name+'.npz')),
                ('import_sha',S/'imports'/(name+'.json')),('mesh_sha',L/'inputs'/(name+'.npz'))]:
        assert sha_file(f)==p[k]
    assert sha_file(WORK/'study/lattice'/(name[0]+'.npz'))==p['lattice']
    d=load_json(S/'design'/(name+'.json'))
    assert d['geometry']['ok'] and d['key']==p['key'] and d['pose']['angles']==p['angles_deg']
    assert d['parent']==p['parent']
    if p['role']=='trial':
        assert p['analysis']['prediction']>p['analysis']['eps'] and p['analysis']['protected']
    return p
def validate_input(w):
    p=pinned(w.name)
    meta=load_json(w/'manifest.json')
    assert meta['design']==p['name']==w.name and meta['cfg']==spec()
    assert meta['canonical'] and meta['fixture_id']==rig_id() and meta['fixture']==environment() and meta['newton']=='hnlin'
    assert meta['key']==p['key'] and meta['angles_deg']==p['angles_deg'] and meta['sha_table']==p['table']
    assert meta['sha_java']==sha_file(w/'Robot17.java') and meta['sha_audit_mesh']==sha_file(w/'audit_mesh.npz')
    g,r=geometry(w/'audit_mesh.npz',S/'imports'/(w.name+'.json'))
    assert r['mesh']==p['lattice'] and r['key']==p['key'] and bool(g['static_ok'])
    assert r['id']==w.name
    with np.load(L/'inputs'/(w.name+'.npz'),allow_pickle=False) as raw:
        assert set(g)==set(raw)
        for k in g:np.testing.assert_array_equal(g[k],raw[k])
    java=(w/'Robot17.java').read_text(encoding='ascii')
    assert all(java.count(k)==1 for k in ('"dtech","hnlin"','"maxiter",48','"tstepsbdf","manual"',
             'range(0,0.001,','"bdforder","2"','"timestepbdf",dt','"rtol",1e-6','"atolglobal","1e-9"','.runAll();'))
    return meta,dict(angles=p['angles_deg'],key=p['key'])
def status(w,state,**kw):
    dump(w/'status.json',dict(state=state,at=time.time(),**kw))
    print(now(),w.name,state,flush=True)
def observe(cp,w,stamp,start):
    root=psutil.Process(cp.pid)
    info=dict(code=w.name,started=stamp,epoch=start,worker=cp.pid,cores=[],peak_mib=0.,peak_tree_mib=0.,
              version_61=False,done_marker=False)
    offset=0;tail=b'';head=[];seen={};last=0.;prior=-1
    while True:
        rc=cp.poll();ts=time.time()
        mem=0.
        try:
            for child in [root]+root.children(recursive=True):
                try:
                    mem+=child.memory_info().rss/2**20
                    cpu=child.cpu_times();seen[child.pid]=cpu.user+cpu.system
                except psutil.Error:pass
        except psutil.Error:pass
        info['peak_mib']=info['peak_tree_mib']=max(info['peak_mib'],mem)
        with (w/'batch.log').open('rb') as f:
            f.seek(offset);ls=(tail+f.read()).split(b'\n');offset=f.tell()
        tail=ls.pop()
        for b in ls:
            if len(b)>2048:continue
            line=b.decode('gb18030',errors='replace').strip()
            if line.startswith('M17 VERSION '):info['version_61']='6.1' in line
            if line.startswith('M17 START '):info['solver_started']=ts
            if line.startswith('M17 SOLVE_S '):info['solve_s']=float(line.split()[2])
            if line.startswith('M17 SOLVED '):info['java_solved']=float(line.split()[2])
            if line.startswith('M17 DONE '):info.update(done_marker=True,java_done=float(line.split()[2]))
            core=re.search(r'(\d+)\s*(?:个内核|cores?\b)',line)
            if core and int(core.group(1)) not in info['cores']:info['cores'].append(int(core.group(1)))
            if len(line)<260 and re.match(r'^(Step\b|步|时间步|\d+\s+[-+0-9.])',line,re.I):head.append(line)
        if rc is not None or ts-last>=10:
            if head:
                diag=inspect_steps(head)
                cur=diag['evidence']['last']
                if cur:info.update(step=cur['step'],ms=cur['t_ms'])
                if any(diag['first_'+k] for k in ['retiming','tfail','nlfail']):info.setdefault('alert',diag['first_issue'])
            if info['cores'] and info['cores']!=[8]:info.setdefault('alert','wrong cores')
            info.update(elapsed_s=ts-start,at=now(),cpu_s=sum(seen.values()))
            if info.get('step',0)>=25 and 'solver_started' in info:
                info['remaining_s']=max(0.,(ts-info['solver_started'])*(1200/info['step']-1))
            if rc is not None:info.update(exit_code=rc,finished=now())
            dump(w/'observed.json',info)
            with (w/'samples.csv').open('a',encoding='utf8') as f:
                print(ts,info.get('step',''),round(mem,2),round(info['cpu_s'],3),sep=',',file=f)
            if info.get('step',0)//150>prior:
                prior=info.get('step',0)//150
                print(now(),w.name,info.get('step'),info['cores'],'elapsed',round(ts-start),flush=True)
            last=ts
        if rc is not None:return info
        time.sleep(3)
def verify_job(w):
    meta,seed=validate_input(w)
    name=w.name;token=load_json(w/'reserved.json');done=load_json(w/'process.json')
    obs=load_json(w/'observed.json')
    assert done['rc']==0 and done['log_sha']==sha_file(w/'batch.log')
    assert token['sha_java']==meta['sha_java'] and token['plan']==sha_file(S/'plans'/(name+'.json'))
    assert token['start']>=load_json(S/'plans'/(name+'.json'))['time_epoch']
    assert obs['exit_code']==0 and obs['done_marker'] and obs['version_61'] and obs['cores']==[8]
    status(w,'CHECKING')
    audit(w)
    a=load_json(w/'motion.json');steps=load_json(w/'steps.json')
    assert not a['pending'] and steps['ok'] and steps['evidence']['records'] in [1200,1201]
    assert a['stability']['policy_id']==policy_id()
    assert all(a['checks'][k] for k in ('at_rest','centroid','mass','magnetization','geometry'))
    assert done['log_sha']==sha_file(w/'batch.log')
    status(w,'AUDITED',newton='hnlin',key=meta['key'],log_sha=done['log_sha'],motion=a['status'],seconds=done['seconds'])
    result,cycles,works=case(w,name,seed,load_json(w/'status.json'))
    metrics=build_metrics(name)
    folder=S/'children'/name
    timing=dict(code=name,start=stamp(token['start']),finished=now(),cores=obs['cores'],cpu_s=obs['cpu_s'],
        batch_s=done['seconds'],solve_s=obs['solve_s'],export_s=obs['java_done']-obs['java_solved'],
        compile_s=token['compile_s'],peak_mib=obs['peak_mib'],total_s=time.time()-token['prepared'])
    dump(folder/'audit.json',dict(verification='AUDITED',motion_route=a['route'],manifest=meta,
          timing=timing,steps=steps,log_sha=done['log_sha'],checks=a['checks'],failures=a['failed'],
          rigid_rms=a['rigid_rms_mm'],rigid_peak=a['rigid_peak_mm'],min_shell_y=a['minimum_shell_y_mm'],
          volume_error=a['device_volume_error'],jacobian=a['jacobian'],cm_error_mm=a['cm_error_mm'],
          plan_digest=token['plan'],result=result))
    csv_file(folder/'cycles.csv',cycles);csv_file(folder/'work.csv',works)
    csv_file(folder/'events.csv',[dict(code=name,**ev) for ev in a['stability']['events']],EVENT)
    csv_file(folder/'sensitivity.csv',[dict(code=name,**v) for v in sweep(a)])
    csv_file(folder/'summary.csv',[dict(code=name,state='AUDITED',**result)])
    return metrics
def stamp(t):return datetime.datetime.fromtimestamp(t).astimezone().isoformat(timespec='seconds')
def run_one(name):
    check_core()
    assert next_case(LOCAL) is None and (S/'selection.md').exists()
    assert not active() and len(psutil.Process().cpu_affinity())>=8
    ok_budget()
    if psutil.virtual_memory().available<1.25*2**30 or shutil.disk_usage(L).free<1.55*2**30:
        raise RuntimeError('inspect memory or disk before proceeding')
    w=JOBS/name
    assert not w.exists()
    p=pinned(name)
    assert p['time_epoch']>=cap()['start_epoch']
    for old in JOBS.glob('*/reserved.json'):
        v=load_json(old)
        if v['key']==p['key']:
            assert p['role']=='repeat' and v['name']==p['analysis']['reference']
    binpath=Path(os.environ['COMSOL_ROOT'])/'bin'/'win64'
    compiler=binpath/'comsolcompile.exe';batch=binpath/'comsolbatch.exe'
    assert compiler.is_file() and batch.is_file()
    prepared=time.time()
    build(w,spec(),L/'inputs'/(name+'.npz'),S/'imports'/(name+'.json'),newton='hnlin')
    env=os.environ.copy()
    for key in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS','MKL_DYNAMIC','OMP_THREAD_LIMIT','KMP_AFFINITY'):
        env.pop(key,None)
    env.update(TEMP=str(w),TMP=str(w))
    phase='compile'
    try:
        meta,_=validate_input(w)
        status(w,'COMPILING')
        ct=time.time()
        with (w/'compile.log').open('xb') as f:
            sp.run([str(compiler),'Robot17.java'],cwd=w,stdout=f,stderr=sp.STDOUT,env=env,check=True,creationflags=sp.CREATE_NO_WINDOW)
        assert (w/'Robot17.class').is_file()
        compile_s=time.time()-ct
        meta,_=validate_input(w)
        out=w/'run.mph'
        if shutil.disk_usage(L).free<3.5*2**30:
            other=Path(os.environ['LOCALAPPDATA'])/'Codex'/'MAG017E-two-chains'/'models'/name
            assert shutil.disk_usage(Path(os.environ['LOCALAPPDATA'])).free>3*2**30
            other.mkdir(exist_ok=False,parents=True)
            out=other/'run.mph'
        ok_budget();assert not active()
        t=time.time()
        dump(w/'reserved.json',dict(name=name,prepared=prepared,compile_s=compile_s,sha_java=meta['sha_java'],
             start=t,plan=sha_file(S/'plans'/(name+'.json')),key=p['key'],model_destination=str(out)),True)
        phase='forward';status(w,'RUNNING')
        with (w/'batch.log').open('xb') as log:
            cp=sp.Popen([str(batch),'-np','8','-inputfile','Robot17.class','-outputfile',str(out)],
                        cwd=w,env=env,stdout=log,stderr=sp.STDOUT,creationflags=sp.CREATE_NO_WINDOW)
            dump(w/'pid.json',dict(pid=cp.pid,epoch=t),True)
            obs=observe(cp,w,stamp(t),t)
        dump(w/'process.json',dict(rc=cp.returncode,log_sha=sha_file(w/'batch.log'),seconds=time.time()-t),True)
        assert cp.returncode==0
        phase='verification'
        return verify_job(w)
    except BaseException as exc:
        status(w,'STOPPED',phase=phase,error=type(exc).__name__,message=str(exc)[:220])
        raise
if __name__=='__main__':
    assert len(sys.argv)==2
    with exclusive(L/'trial.lock'):
        run_one(sys.argv[1])
