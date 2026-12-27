"""Only entry to the native solver. Independent background processes, no inherited model state."""
from instrument import *
WORK=Path(os.environ.get('MAG016_WORK',Path(os.environ.get('LOCALAPPDATA',LOC))/'MAG016-99b180f'))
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
    if remain()<=0:raise Budget('elapsed')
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
def status(state,**kw):
    with LOCK:
        b=ledger()
        row=dict(pid=os.getpid(),at=now(),state=state,remaining_s=round(remain()),**kw)
        for kind in ['full','short']:row[kind]=sum(q['kind']==kind for q in b['items'])
        put(LOC/'status.json',row)
        log('stage',state,row['full'],row['short'],row['remaining_s'])
def reserve(label,name,kind,code):
    with LOCK:
        b=ledger()
        if b['epoch'] is None:b.update(epoch=time.time(),start=now(),limit=P['deadline_s'])
        if remain()<90:raise Budget('budget '+label)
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
def summary(lines):
    steps=[]
    for line in lines:
        fields=line.replace(' out ',' ').split()
        if len(fields)==11 and fields[0].isdigit() and fields[8].isdigit() and fields[0]!='0':
            steps.append([int(fields[0]),float(fields[1])*1000,float(fields[2])*1000,int(fields[8])])
    head=int(np.argmax([s[1] for s in steps]))+1 if steps else 0
    return dict(last=steps[head-1] if steps else [],backward_last=steps[-1] if len(steps)>head else None,
                retimed=[s for s in steps if s[2]<.99999][:50],accepted=len(steps),
                consecutive=all(i+1==s[0] for i,s in enumerate(steps)),version=[u for u in lines if u.startswith(('M16 VERSION','M16 LICENSE','M16 SENS','M16 START','M16 SOLVED','M16 DONE'))])
def call(label,rec):
    w=WORK/label
    for k,args in [('compile',['comsolcompile.exe','Robot16.java']),('batch',['comsolbatch.exe','-np','2','-inputfile','Robot16.class','-outputfile','run.mph'])]:
        clock_guard()
        with (w/(k+'.log')).open('wb') as stream:
            begun=time.time()
            p=subprocess.Popen([str(BIN/args[0]),*args[1:]],cwd=w,stdout=stream,stderr=subprocess.STDOUT,creationflags=subprocess.CREATE_NO_WINDOW)
            log(label,k,p.pid)
            put(w/'pid.json',dict(label=label,stage=k,pid=p.pid,start=now()))
            try:
                lim=150 if k=='compile' else (600 if rec['kind']=='short' else P['deadline_s'])
                until=time.time()+min(lim,max(.1,remain()-25))
                changes=[];last=-1
                while True:
                    try:
                        rc=p.wait(timeout=max(.1,min(10.,until-time.time())))
                        break
                    except subprocess.TimeoutExpired:
                        if time.time()>=until:raise
                        if k=='batch' and rec['kind']=='full':
                            for message in reversed(raw(label)):
                                f=message.replace(' out ',' ').split()
                                if len(f)==11 and f[0].isdigit() and f[8].isdigit():
                                    if int(f[0])!=last:
                                        last=int(f[0])
                                        changes.append([round(time.time()-rec['clock'],2),last,float(f[1]),int(f[4])])
                                        put(LOC/(label+'_time.json'),changes)
                                    break
                if changes:rec.update(progress=changes)
            except subprocess.TimeoutExpired:
                p.kill();p.wait();raise
            finally:
                put(w/'pid.json',dict(label=label,pid=p.pid,exit=now(),rc=p.returncode))
            rec[k]=[rc,round(time.time()-begun,2)]
            if rc:raise RuntimeError((k,rc))
            if k=='compile':assert (w/'Robot16.class').exists()
def solve(label,name,end=.96,mode="forward",dt=.001):
    dest=TRIAL/(label+'.json');w=WORK/label
    if dest.exists():
        r=read(dest);assert r['name']==name and r['end']==end and r['mode']==mode and r['dt']==dt and r['key']==restore(name)[2]['key']
        if r['state']=='reserved':raise RuntimeError('unresolved reservation '+label)
        return r
    kind='full' if end>=.48 else 'short'
    if kind=='short':assert 0<end<=.09
    code,tb=generate(name,end,mode,dt)
    w.mkdir(exist_ok=True,parents=True)
    sh=hashlib.sha256(code.encode('ascii')).hexdigest()
    r=dict(label=label,name=name,kind=kind,key=restore(name)[2]['key'],model=P['model'],source='COMSOL',clock=time.time(),start=now(),end=end,code=sh,
           mesh=filehash(FIXED),state='reserved',mode=mode,dt=dt,settings=digest([S,P,dt,mode.split('-')[0],filehash(ROOT/'first.py'),filehash(ROOT/'Robot16.java'),filehash(FIXED)]))
    if mode=='mixed-extended':
        r.update(maxiter=48,base_settings=r['settings'],settings=digest([r['settings'],'maxiter',48]))
    reserve(label,name,kind,sh);put(dest,r)
    try:
        write(w/'Robot16.java',code);call(label,r)
        parse_completed(r,tb)
    except Exception as ex:
        lines=raw(label)
        if not lines and (w/'compile.log').exists():lines=(w/'compile.log').read_bytes().decode('gb18030',errors='replace').splitlines()
        msgs=[t[:180] for t in lines if t.strip() and not t.startswith(('M16 NODE','M16 DATA','M16 MAT','Memory:','-----')) and 'workplace' not in t and 'Users' not in t]
        r.update(state='failed',reason=repr(ex)[:200],trace=summary(lines),messages=msgs[-22:])
        traceback.print_exc()
    r.update(finish=now());put(dest,r);settle(label,r['state'])
    log('finished',label,r['state']);return read(dest)

def parse_completed(r,tb):
        label=r['label'];mode=r['mode'];w=WORK/label
        lines=raw(label)
        r.update(log_hash=filehash(w/'batch.log'),trace=summary(lines))
        imp=np.stack([np.fromstring(t[11:],sep=' ') for t in lines if t.startswith('M16 IMPORT ')])
        assert len(imp)==tb.shape[1]
        np.testing.assert_allclose(imp[:,1],tb.sum(0),rtol=1e-9,atol=1e-9)
        r.update(table_max_error=imp[:,2].max())
        assert r['table_max_error']<1e-12
        if not any(l.startswith('M16 DONE ') for l in lines):raise ValueError('no completion marker')
        if mode=='look':
            r.update(state='solved',field=[l for l in lines if l.startswith('M16 FIELD')])
        else:
            collect(lines,r)

def recover_timing(label):
    """Re-read the completed exports hit by an early progress-timer shadowing bug. No solve."""
    assert label in ('T4','T8')
    dest=TRIAL/(label+'.json');w=WORK/label
    r=read(dest)
    if r['state']!='failed' or 'unsupported operand type(s) for -' not in r.get('reason',''):return
    exitinfo=read(w/'pid.json')
    assert exitinfo['rc']==0 and exitinfo['label']==label
    b=ledger();q=next(e for e in b['items'] if e['label']==label)
    assert q['code']==filehash(w/'Robot16.java')==r['code']
    assert q['state']=='failed'
    code,tb=generate(r['name'],r['end'],r['mode'],r['dt'])
    assert hashlib.sha256(code.encode('ascii')).hexdigest()==r['code']
    r['archive_repair']=dict(at=now(),original_error=r.pop('reason'),exit_code=0,
       note='Original raw export read again. Wall interval retained. Batch seconds estimated from reservation minus compile.')
    r.pop('messages')
    r['batch']=[0,round(q['seconds']-r['compile'][1],2)]
    parse_completed(r,tb)
    assert r['state']=='solved'
    q.update(state='solved',archive_repair=now())
    put(dest,r);put(BOOK,b)
    log('recovered',label,r['measure'])

def collect(lines,r):
        name=r['name'];end=r['end'];label=r['label']
        r.update(export=[l for l in lines if l.startswith("M16 TERMINAL")])
        data=np.stack([np.fromstring(t[9:],sep=' ') for t in lines if t.startswith('M16 DATA ')])
        node=np.stack([np.fromstring(t[9:],sep=' ') for t in lines if t.startswith('M16 NODE ')])
        g=mesh(name);n=round(end/.003)+1
        assert data.shape==(n,15) and node.shape==(n,1+3*len(g['x']))
        assert np.isfinite(data).all() and np.isfinite(node).all()
        np.testing.assert_allclose(node[:,0],np.arange(n))
        np.testing.assert_allclose(data[:,0],np.arange(n)*.003,atol=1.e-10)
        assert f"M16 MESH {len(g['x'])} {len(g['e'])}" in lines
        u=node[:,1:].reshape(n,3,-1).transpose(0,2,1)
        assert abs(u).max()<2e9 and abs(u[0]).max()==0
        pack(LOC/label/'native.npz',data=data,nm=u.astype('i4'))
        r.update(state='solved',frames=n)
        if r['mode'].endswith('field'):r.update(measure=decode(label,r,lines,g))

def decode(label,r,lines,g):
    from gauss import direct,unpack
    a=load(LOC/label/'native.npz');t=a['data']
    z=unpack(g,lines)
    cm,dx=direct(g,a['nm'][-1])
    ref=1000*t[:,2]/t[:,1]
    vals=np.fromstring(next(l for l in lines if l.startswith('M16 TERMINAL ')).split('[')[1].split(']')[0],sep=',')
    np.testing.assert_allclose(vals,ref,atol=1e-8,rtol=1e-10)
    assert abs(cm-ref[-1])<1e-6
    track=summary(lines)
    assert track['consecutive'] and abs(track['last'][1]-r['end']*1e3)<1e-5 and abs(track['backward_last'][1])<1e-5
    pack(OUT/'adjoint'/(label+'.npz'),table=z,direct=dx)
    return dict(total_norm=np.linalg.norm(z),direct_norm=np.linalg.norm(dx),history_norm=np.linalg.norm(z-dx),
                contact_norm=np.linalg.norm(z[:,5:]),max_column=abs(z).max(axis=0),objective_error=abs(vals-ref).max(),
                terminal_mm=vals[-1],adjoint_sha=sha(z))

if __name__=='__main__':
    from concurrent.futures import ThreadPoolExecutor
    def run(spec):
        label,mode,end,*dt=spec.split(',')
        return solve(label,'S00',float(end),mode,float(dt[0]) if dt else .001)
    with exclusive(),ThreadPoolExecutor(2) as pool:
        for rec in pool.map(run,sys.argv[1:]):print(rec['label'],rec['state'],rec.get('reason','ok'))
