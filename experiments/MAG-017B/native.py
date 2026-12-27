"""Only entry to the native solver. Independent background processes, no inherited model state."""
from instrument import *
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
def clock_guard():
    if (LOC/'PAUSE').exists():raise Budget('soft pause')
    if remain()<=0:raise Budget('elapsed')
    if len(ledger()['items'])>=P['max_launches']:raise Budget('launches')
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
def reserve(label,name,kind,code):
    with LOCK:
        b=ledger()
        if b['epoch'] is None:b.update(epoch=time.time(),start=now(),limit=P['deadline_s'])
        clock_guard()
        if remain()<=0 or len(b['items'])>=P['max_launches']:raise Budget('budget '+label)
        assert not any(q['label']==label for q in b['items'])
        assert sum(q['state']=='reserved' for q in b['items'])<2
        b['items'].append(dict(label=label,name=name,kind=kind,state='reserved',at=now(),epoch=time.time(),code=code))
        put(BOOK,b)
def settle(label,state):
    with LOCK:
        b=ledger();q=next(u for u in b['items'] if u['label']==label)
        q.update(state=state,end=now(),seconds=time.time()-q['epoch']);put(BOOK,b)
def raw(label):
    f=WORK/label/'batch.log'
    if not f.exists():return []
    return f.read_bytes().decode('gb18030',errors='replace').splitlines()
def dt_case(name):return .0005 if name[0]=='N' else P['dt_s']
def summary(lines):
    dt=next((float(v.split()[2])*1.e3 for v in lines if v.startswith('M17 START ')),1.)
    steps=[]
    for line in lines:
        fields=line.replace(' out ',' ').split()
        if len(fields)==11 and fields[0].isdigit() and fields[8].isdigit() and fields[0]!='0':
            steps.append([int(fields[0]),float(fields[1])*1000,float(fields[2])*1000,int(fields[8])])
    head=int(np.argmax([s[1] for s in steps]))+1 if steps else 0
    return dict(last=steps[head-1] if steps else [],backward_last=steps[-1] if len(steps)>head else None,
                retimed=[s for s in steps if s[2]<dt*.99999][:50],accepted=len(steps),
                consecutive=all(i+1==s[0] for i,s in enumerate(steps)),version=[u for u in lines if u.startswith(('M17 VERSION','M17 LICENSE','M17 SENS','M17 START','M17 SOLVED','M17 DONE'))])
def progress(label):
    for line in reversed(raw(label)):
        f=line.replace(' out ',' ').split()
        if len(f)==11 and f[0].isdigit() and f[8].isdigit():
            return dict(step=int(f[0]),ms=round(float(f[1])*1000,5),at=now())
    return {}

def execute(r,tb,code):
    label=r['label'];w=WORK/label
    w.mkdir(exist_ok=True,parents=True)
    tmp=LOC/'tmp'/label;tmp.mkdir(exist_ok=True,parents=True)
    env=dict(os.environ,TMP=str(tmp),TEMP=str(tmp))
    write(w/'Robot17.java',code)
    for k,args in [('compile',['comsolcompile.exe','Robot17.java']),('batch',['comsolbatch.exe','-np','2','-inputfile','Robot17.class','-outputfile','run.mph'])]:
        clock_guard()
        if k=='batch':
            if shutil.disk_usage(w).free<2.5e9 or shutil.disk_usage('C:/').free<1.e9:raise Budget('disk')
            reserve(label,r['name'],r['mode'],r['code']);r['state']='reserved'
            put(TRIAL/(label+'.json'),r)
        with (w/(k+'.log')).open('wb') as stream:
            begun=time.time()
            p=subprocess.Popen([str(BIN/args[0]),*args[1:]],cwd=w,env=env,stdout=stream,stderr=subprocess.STDOUT,creationflags=subprocess.CREATE_NO_WINDOW)
            log(label,k,p.pid)
            meta=dict(label=label,stage=k,pid=p.pid,start=now())
            put(w/'pid.json',meta)
            changes=[];last=-1
            while True:
                try:
                    rc=p.wait(timeout=15);break
                except subprocess.TimeoutExpired:
                    if k=='batch':
                        point=progress(label)
                        if point and point['step']!=last:
                            last=point['step'];changes.append(point)
                            put(w/'progress.json',changes)
                    elif time.time()-begun>240:
                        p.kill();p.wait();raise
            put(w/'pid.json',dict(**meta,exit=now(),rc=p.returncode))
            r[k]=[rc,round(time.time()-begun,2)]
            if rc:raise RuntimeError((k,rc))
            if k=='compile':assert (w/'Robot17.class').exists()
    parse_completed(r,tb)

def fail(r,ex):
    w=WORK/r['label'];lines=raw(r['label'])
    if not lines and (w/'compile.log').exists():lines=(w/'compile.log').read_bytes().decode('gb18030',errors='replace').splitlines()
    msgs=[t[:180] for t in lines if t.strip() and not t.startswith(('M17 NODE','M17 DATA','M17 MAT','Memory:','-----')) and 'workplace' not in t and 'Users' not in t]
    r.update(state='failed',reason=repr(ex)[:450],trace=summary(lines),messages=msgs[-22:])
    traceback.print_exc()
def finish(r):
    label=r['label'];r.update(finish=now())
    put(TRIAL/(label+'.json'),r)
    if any(t['label']==label for t in ledger()['items']):settle(label,r['state'])
    log('finished',label,r['state']);return read(TRIAL/(label+'.json'))
def recover():
    # Never dispatch past an in-flight process, even when the launcher exited.
    for q in ledger()['items']:
        if q['state']!='reserved':continue
        label=q['label'];dest=TRIAL/(label+'.json');w=WORK/label
        r=read(dest);pid=read(w/'pid.json')
        if 'exit' not in pid and alive(pid['pid']):raise RuntimeError('still running: '+label)
        if r['state']=='reserved':
            try:
                assert filehash(w/'Robot17.java')==q['code']==r['code']
                parse_completed(r,mesh(r['name'])['tb'])
                r['recovered']=now()
            except Exception as ex:fail(r,ex)
        finish(r)

def alive(pid):
    import ctypes
    lib=ctypes.windll.kernel32
    lib.OpenProcess.restype=ctypes.c_void_p
    handle=lib.OpenProcess(0x00100000,False,pid)
    if not handle:return False
    try:return lib.WaitForSingleObject(ctypes.c_void_p(handle),0)==258
    finally:lib.CloseHandle(ctypes.c_void_p(handle))

def solve(label,name,end=.96,mode='forward',dt=.001,maxiter=48):
    assert re.fullmatch('[A-Za-z0-9_]+',label) and dt==dt_case(name)
    dest=TRIAL/(label+'.json');w=WORK/label
    key=restore(name)[2]['key']
    if dest.exists():
        r=read(dest)
        assert r['maxiter']==maxiter and r['name']==name and r['end']==end and r['mode']==mode and r['dt']==dt and r['key']==key
        if r['state']=='reserved':raise RuntimeError('unresolved reservation '+label)
        return r
    clock_guard()
    code,tb=generate(name,end,mode,dt)
    if maxiter!=48:
        assert maxiter==80 and code.count('set("maxiter",48)')==1
        code=code.replace('set("maxiter",48);','set("maxiter",80);sf.feature("fc").set("minstep",1.e-7);')
    sh=hashlib.sha256(code.encode('ascii')).hexdigest()
    assert code.endswith('\n')
    fixed=filehash(lattice(name))
    r=dict(label=label,name=name,key=key,model=P['model'],source='COMSOL',start=now(),end=end,code=sh,table=sha(tb),
           mesh=fixed,state='preparing',mode=mode,dt=dt,maxiter=maxiter,guard='auto damping floor 1e-7' if maxiter==80 else 'standard',settings=digest([S,P,dt,filehash(ROOT/'first.py'),filehash(ROOT/'Robot17.java'),fixed]))
    try:execute(r,tb,code)
    except Budget:raise
    except Exception as ex:
        if (w/'pid.json').exists():
            pid=read(w/'pid.json')
            if 'exit' not in pid and alive(pid['pid']):raise
        fail(r,ex)
    return finish(r)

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
        if r['mode']=='adjoint':r.update(measure=decode(label,r,lines,g))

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
    assert np.all(np.isfinite(vec)) and np.linalg.norm(grad)>1e-10
    np.testing.assert_allclose(grad,probe,rtol=1e-6,atol=1e-8)
    pack(LOC/'adjoint'/(label+'.npz'),table=z,direct=dx,angle=grad,probe=probe)
    return dict(rad_gradient=grad,fd_stress_gradient=probe,angle_error=abs(probe-grad),field_on_ms=[240.,r['end']*1000],
                total_norm=np.linalg.norm(z),direct_norm=np.linalg.norm(dx),history_norm=np.linalg.norm(z-dx),
                contact_norm=np.linalg.norm(z[:,5:]),max_column=abs(z).max(axis=0),objective_error=abs(vals-ref).max(),
                terminal_mm=vals[-1],adjoint_sha=sha(z))

if __name__=='__main__':
    from concurrent.futures import ThreadPoolExecutor
    def run(spec):
        assert spec in ('B0a4','N0a4','B0a8','N0a8')
        return solve(spec,spec[:2],int(spec[-1])*.12,'adjoint',dt_case(spec),80 if spec.startswith('N') else 48)
    with exclusive(),ThreadPoolExecutor(2) as pool:
        recover()
        for rec in pool.map(run,sys.argv[1:]):print(rec['label'],rec['state'],rec.get('reason','ok'))
