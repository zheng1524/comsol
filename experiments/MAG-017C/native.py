"""Only entry to the native solver. Independent background processes, no inherited model state."""
from instrument import *
from machine import psutil,resources
from gate import gates,Halt
from concurrent.futures import ThreadPoolExecutor,as_completed
WORK=LOC/'batch'
import shutil
WORK.mkdir(exist_ok=True,parents=True)
import threading,msvcrt,subprocess,contextlib,re,traceback
P=read(ROOT/'protocol.json')
BOOK=OUT/'budget.json'
TRIAL=OUT/'runs'
LOCK=threading.RLock()
BIN=Path(os.getenv('COMSOL_ROOT',r'D:\comsol\COMSOL61\Multiphysics'))/'bin'/'win64'
class Budget(Exception):pass
def ledger():
    return read(BOOK) if BOOK.exists() else dict(items=[],epoch=None)
def remain():
    b=ledger()
    return P['deadline_s']-(time.time()-b['epoch']) if b['epoch'] else P['deadline_s']
def clock_guard(count=1):
    if (LOC/'PAUSE').exists():raise Budget('soft pause')
    if remain()<=0:raise Budget('elapsed')
    if len(ledger()['items'])+count>P['max_launches']:raise Budget('launches')
@contextlib.contextmanager
def exclusive():
    with (LOC/'worker.lock').open('a+b') as f:
        f.seek(0)
        try:msvcrt.locking(f.fileno(),msvcrt.LK_NBLCK,1)
        except OSError:raise RuntimeError('Queue active')
        put(LOC/'owner.json',dict(pid=os.getpid(),at=now(),args=sys.argv[1:]))
        try:yield
        finally:
            put(LOC/'owner.json',dict(pid=os.getpid(),exit=now(),args=sys.argv[1:]))
            f.seek(0);msvcrt.locking(f.fileno(),msvcrt.LK_UNLCK,1)
def raw(label):
    f=WORK/label/'batch.log'
    if not f.exists():return []
    return f.read_bytes().decode('gb18030',errors='replace').splitlines()
def summary(lines):
    dt=next((float(v.split()[2])*1.e3 for v in lines if v.startswith('M17 START ')),1.)
    steps=[]
    for line in lines:
        fields=line.replace(' out ',' ').split()
        if len(fields)==11 and fields[0].isdigit() and fields[8].isdigit() and fields[0]!='0':
            steps.append([int(fields[0]),float(fields[1])*1000,float(fields[2])*1000,int(fields[8])])
    head=int(np.argmax([s[1] for s in steps]))+1 if steps else 0
    cores=sorted({int(k) for l in lines for k in re.findall(r'(\d+)\s*(?:个内核|cores?\b)',l)})
    return dict(cores=cores,step_sha=digest(steps),uniform=all(abs(ms-(i+1 if i<head else 2*head-i-1))<1.e-5 and abs(dtms-1)<1.e-7 and not nf for i,(_,ms,dtms,nf) in enumerate(steps)),last=steps[head-1] if steps else [],backward_last=steps[-1] if len(steps)>head else None,
                retimed=[s for s in steps if s[2]<dt*.99999][:50],accepted=len(steps),
                consecutive=all(i+1==s[0] for i,s in enumerate(steps)),version=[u for u in lines if u.startswith(('M17 VERSION','M17 SENS','M17 START','M17 SOLVED','M17 DONE'))])
def progress(label):
    for line in reversed(raw(label)):
        f=line.replace(' out ',' ').split()
        if len(f)==11 and f[0].isdigit() and f[8].isdigit():
            return dict(step=int(f[0]),ms=round(float(f[1])*1000,5),at=now())
    return {}


def runfile(label):return TRIAL/(label+'.json')
def reserve(r):
    with LOCK:
        b=ledger()
        clock_guard()
        gates.guard(r['branch'],r['retest'])
        t=time.time()
        if b['epoch'] is None:b.update(epoch=t,start=now(),limit=P['deadline_s'])
        assert len(b['items'])<min(18,P['max_launches']) and t-b['epoch']<min(28800,P['deadline_s'])
        assert not any(x['label']==r['label'] for x in b['items'])
        assert sum(x['state']=='reserved' for x in b['items'])<min(4,P['parallel'])
        r.update(batch_epoch=t,state='reserved')
        b['items'].append(dict(label=r['label'],branch=r['branch'],group=r['group'],np=r['np'],state='reserved',epoch=t,at=now(),code=r['code']))
        put(BOOK,b);put(runfile(r['label']),r)
def finish(r):
    with LOCK:
        r.update(finish=now(),finished_epoch=time.time())
        r['e2e_s']=r['finished_epoch']-r['epoch']
        put(runfile(r['label']),r)
        b=ledger()
        for q in b['items']:
            if q['label']==r['label']:
                q.update(state=r['state'],exit=r['finished_epoch'],end=now())
                put(BOOK,b)
    return read(runfile(r['label']))

def monitor(p,r,w):
    proc=psutil.Process(p.pid);peak=0;times={};samples=[];cpu=0.;t0=time.time()
    while True:
        try:
            procs=[proc]+proc.children(recursive=True)
            mem=0
            for sub in procs:
                with sub.oneshot():
                    v=sub.cpu_times();times[sub.pid]=v.user+v.system
                    mem+=sub.memory_info().rss
            cpu=sum(times.values())
            peak=max(peak,mem)
        except (psutil.NoSuchProcess,psutil.AccessDenied):pass
        t=time.time()
        if not samples or t-samples[-1][0]>=3:
            lines=raw(r['label'])
            steps=progress(r['label']) if lines else {}
            samples.append([t,cpu,peak/2**20,len(times),steps.get('step',0)])
            if any(x.startswith('M17 START ') for x in lines) and 'solve_start' not in r:r['solve_start']=t
            if any(x.startswith('M17 SOLVE_S ') for x in lines) and 'solve_end' not in r:r['solve_end']=t
            if 'checkout_seen' not in r and any(x.startswith('M17 CHECK_S ') for x in lines):r['checkout_seen']=t-t0
            put(w/'progress.json',dict(at=now(),sample=samples[-1],cores=summary(lines)['cores'],point=steps))
            put(w/'samples.json',samples)
        try:
            p.wait(timeout=1)
            break
        except subprocess.TimeoutExpired:pass
    wall=time.time()-t0
    r.update(peak_mib=peak/2**20,cpu_s=cpu,cpu_avg=cpu/wall,tree_processes=len(times),wall_s=wall,rc=p.returncode)
    pack(OUT/'usage'/(r['label']+'.npz'),samples=np.array(samples))

def extract(r,tb):
    lines=raw(r['label']);s=summary(lines)
    r.update(trace=s,opt_available='M17 LICENSE true' in lines,
             license_wait_flag=any(re.search(r'waiting for (a )?license|license queue|等待.*许可',x,re.I) for x in lines),
             log_hash=filehash(WORK/r['label']/'batch.log'))
    for k,tag in [('solve_s','SOLVE_S'),('product_check_s','CHECK_S')]:
        val=[float(l.split()[2]) for l in lines if l.startswith('M17 '+tag+' ')]
        if val:r[k]=val[0]
    if r.get('rc',1)!=0 or not any(x.startswith('M17 DONE ') for x in lines):
        r.update(state='failed',issue='retiming' if s['retimed'] else 'batch_exit');return
    if s['cores']!=[r['np']]:r.update(state='failed',issue='core_count');return
    assert any('6.1' in v and '252' in v for v in s['version'])
    assert r['solve_s']>0 and r['wall_s']>=r['solve_s'] and r['cpu_s']>0
    assert 'solve_start' in r and r['peak_mib']>0
    r.setdefault('solve_end',r['solve_start']+r['solve_s'])
    if r['mode']=='adjoint':assert r['opt_available']
    if s['retimed'] or not s['uniform'] or not s['consecutive'] or s['accepted']!=round(1000*r['end'])*(1+(r['mode']=='adjoint')):
        r.update(state='failed',issue='retiming' if s['retimed'] else 'step_sequence');return
    parse_completed(r,tb)
    if r['mode']=='adjoint':assert r['measure']['total_norm']>0

def launch(spec,barrier):
    label,name,cores,mode,end,branch,group,retest,repair=spec
    assert re.fullmatch('[A-Z0-9_]+',label) and not runfile(label).exists()
    gates.guard(branch,retest)
    assert name in ['B1','B2','B2s'] and (mode=='adjoint' or end==.96)
    assert 1<=cores<=P['physical']
    w=WORK/label
    if w.exists():
        # A soft pause during compilation leaves no solver reservation or output.
        assert not any(q['label']==label for q in ledger()['items'])
        assert not (w/'batch.log').exists() and not (w/'pid.json').exists() and not list(w.glob('*.mph'))
    w.mkdir(exist_ok=True)
    tmp=LOC/'tmp'/label;tmp.mkdir(exist_ok=True,parents=True)
    r=dict(label=label,name=name,mode=mode,branch=branch,group=group,end=end,dt=.001,np=cores,model=P['model'],retest=retest,
           maxiter=P['fallback_maxiter'] if repair=='newton' else P['maxiter'],start=now(),epoch=time.time(),state='preparing',source='COMSOL')
    try:
        code,tb=generate(name,end,mode,.001)
        if repair=='newton':
            assert code.count('set("maxiter",48)')==1
            code=code.replace('set("maxiter",48);','set("maxiter",80);sf.feature("fc").set("minstep",1.e-7);')
        fixed=filehash(lattice(name));st=read(OUT/'static/B1.json');g=mesh(name)
        assert fixed==st['mesh'] and sha(g['x'])==st['coordinates'] and sha(g['e'])==st['connectivity']
        key=restore(name)[2]['key']
        if name=='B1':assert key==st['key'] and sha(tb)==st['table'] and sha(g['M'])==st['M']
        write(w/'Robot17.java',code)
        r.update(mesh=fixed,key=key,table=sha(tb),code=filehash(w/'Robot17.java'),M=sha(g['M']),
                 settings=digest([S,P,filehash(ROOT/'first.py'),filehash(ROOT/'Robot17.java'),fixed]))
        assert r['code']==hashlib.sha256(code.encode('ascii')).hexdigest()
        env=dict(os.environ,TMP=str(tmp),TEMP=str(tmp))
        # BLAS caps are for the Python controller only. Let COMSOL set its own thread pool with -np.
        for var in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS','MKL_DYNAMIC','OMP_THREAD_LIMIT','KMP_AFFINITY'):
            env.pop(var,None)
        with (w/'compile.log').open('wb') as f:
            begin=time.time()
            rc=subprocess.run([str(BIN/'comsolcompile.exe'),'Robot17.java'],cwd=w,env=env,stdout=f,stderr=subprocess.STDOUT,
                              creationflags=subprocess.CREATE_NO_WINDOW,timeout=240).returncode
            r['compile_s']=time.time()-begin
            assert not rc and (w/'Robot17.class').is_file()
        assert not (w/'batch.log').exists() and not list(w.glob('*.mph'))
        clock_guard()
        barrier.wait(timeout=300)
        with (w/'batch.log').open('xb') as f:
            reserve(r)
            args=[str(BIN/'comsolbatch.exe'),'-np',str(cores),'-inputfile','Robot17.class','-outputfile','run.mph']
            p=subprocess.Popen(args,cwd=w,env=env,stdout=f,stderr=subprocess.STDOUT,creationflags=subprocess.CREATE_NO_WINDOW)
            log('launch',label,'np',cores,'pid',p.pid)
            put(w/'pid.json',dict(pid=p.pid,start=now()))
            try:monitor(p,r,w)
            finally:
                p.wait()
                put(w/'pid.json',dict(pid=p.pid,exit=now(),rc=p.returncode))
        extract(r,tb)
    except (Budget,Halt):
        barrier.abort();raise
    except threading.BrokenBarrierError:
        if (LOC/'PAUSE').exists() or remain()<=0:raise Budget('soft pause')
        r.update(state='failed',issue='compile_barrier')
    except Exception as ex:
        barrier.abort()
        (w/'error.log').write_text(traceback.format_exc(),encoding='utf8')
        r.update(state='failed',issue='export_check' if 'rc' in r else 'launch_check',error=type(ex).__name__)
    return finish(r)

def group_run(specs,check):
    clock_guard(len(specs))
    assert 1<=len(specs)<=min(4,P['parallel']) and sum(x[2] for x in specs)<=P['physical']
    sync=threading.Barrier(len(specs))
    records=[]
    with ThreadPoolExecutor(max_workers=len(specs)) as pool:
        pending=[pool.submit(launch,s,sync) for s in specs]
        for fut in as_completed(pending):
            r=fut.result();records.append(r);check(r)
    return records

def parse_completed(r,tb):
        label=r['label'];mode=r['mode'];w=WORK/label
        lines=raw(label)
        r.update(log_hash=filehash(w/'batch.log'),trace=summary(lines))
        imp=np.stack([np.fromstring(t[11:],sep=' ') for t in lines if t.startswith('M17 IMPORT ')])
        assert len(imp)==tb.shape[1]
        np.testing.assert_allclose(imp[:,1],tb.sum(0),rtol=1e-9,atol=1e-9)
        r.update(table_max_error=imp[:,2].max())
        assert r['table_max_error']<1e-12
        if not any(l.startswith('M17 DONE ') for l in lines):raise ValueError('no completion marker')
        collect(lines,r)

def collect(lines,r):
        name=r['name'];end=r['end'];label=r['label']
        r.update(export=[l for l in lines if l.startswith("M17 TERMINAL")])
        data=np.stack([np.fromstring(t[9:],sep=' ') for t in lines if t.startswith('M17 DATA ')])
        node=np.stack([np.fromstring(t[9:],sep=' ') for t in lines if t.startswith('M17 NODE ')])
        g=mesh(name);n=round(end/.003)+1
        assert data.shape==(n,22) and node.shape==(n,1+3*len(g['x']))
        assert np.isfinite(data).all() and np.isfinite(node).all()
        np.testing.assert_allclose(node[:,0],np.arange(n))
        np.testing.assert_allclose(data[:,0],np.arange(n)*.003,atol=1.e-10)
        assert f"M17 MESH {len(g['x'])} {len(g['e'])}" in lines
        u=node[:,1:].reshape(n,3,-1).transpose(0,2,1)
        assert abs(u).max()<2e9 and abs(u[0]).max()==0
        pack(LOC/label/'native.npz',data=data,nm=u.astype('i4'))
        r.update(state='solved',frames=n)
        imp=read(OUT/'imports'/(name+'.json'))
        vec=data[:,18:22].reshape(n,2,2)/data[:,16:18,None]
        ring=np.stack([np.fromstring(l[11:],sep=' ') for l in lines if l.startswith("M17 INPUTM ")])
        np.testing.assert_allclose(ring,np.c_[[1,2],np.deg2rad(imp['angles_deg']),g['M']],rtol=1e-12)
        np.testing.assert_allclose(data[0,16:18]*1e9,imp['phases'][1:3],rtol=0,atol=.001)
        assert np.max(abs(vec-g['M']))<.0001
        np.testing.assert_allclose(data[:,5:7],data[:,18:20]+data[:,20:22],rtol=1e-9,atol=1e-12)
        r.update(core_volume_mm3=data[0,16:18]*1e9,M_A_m=vec[0],M_abs_error=abs(vec-g['M']).max(),input_rows=ring)
        if r['mode']=='adjoint' and r['trace']['uniform']:r.update(measure=decode(label,r,lines,g))

def decode(label,r,lines,g):
    from gauss import direct,unpack
    a=load(LOC/label/'native.npz');t=a['data']
    z=unpack(g,lines)
    cm,dx=direct(g,a['nm'][-1])
    ref=1000*t[:,2]/t[:,1]
    vals=np.fromstring(next(l for l in lines if l.startswith('M17 TERMINAL ')).split('[')[1].split(']')[0],sep=',')
    np.testing.assert_allclose(vals,ref,atol=1e-8,rtol=1e-10)
    assert abs(cm-ref[-1])<1e-6
    track=summary(lines)
    assert track['consecutive'] and abs(track['last'][1]-r['end']*1e3)<1e-5 and abs(track['backward_last'][1])<1e-5
    vec=np.stack([np.fromstring(t[10:],sep=' ') for t in lines if t.startswith("M17 ANGLE ")])
    np.testing.assert_array_equal(vec[:,0],[1,2,3,4])
    grad=vec[:2,1];probe=vec[2:,1]
    assert np.all(np.isfinite(vec)) and np.isfinite(z).all() and np.linalg.norm(z-dx)>1.e-10 and np.linalg.norm(z[:,5:])>0
    if r['end']==.24:assert abs(vec[:,1]).max()<1e-8, 'nonzero dark angle'
    else:assert np.linalg.norm(grad)>1e-10 and np.linalg.norm(probe)>1e-10
    np.testing.assert_allclose(grad,probe,rtol=1e-6,atol=1e-8)
    pack(LOC/'adjoint'/(label+'.npz'),table=z,direct=dx,angle=grad,probe=probe)
    return dict(rad_gradient=grad,fd_stress_gradient=probe,angle_error=abs(probe-grad),field_on_ms=[] if r['end']==.24 else [240.,960.],
                total_norm=np.linalg.norm(z),direct_norm=np.linalg.norm(dx),history_norm=np.linalg.norm(z-dx),
                contact_norm=np.linalg.norm(z[:,5:]),max_column=abs(z).max(axis=0),objective_error=abs(vals-ref).max(),
                terminal_mm=vals[-1],adjoint_sha=sha(z))
