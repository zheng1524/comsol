"""Only entry to the native solver. Independent background processes, no inherited model state."""
from mapping import *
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
def estimate():
    # Per batch. Initial two-core dual-job MAG-014 observation plus margin.
    t=[q['seconds'] for q in ledger()['items'] if q.get('state')=='solved' and q['kind']=='full']
    return max(2200,1.12*max(t,default=0))
def enough(batches,number):
    b=ledger()
    return sum(q['kind']=='full' for q in b['items'])+number<=P['full'] and remain()>=batches*estimate()+130
def reserve(label,name,kind,code):
    with LOCK:
        b=ledger()
        if b['epoch'] is None:b.update(epoch=time.time(),start=now(),limit=P['deadline_s'])
        if sum(q['kind']==kind for q in b['items'])>=P[kind] or remain()<(estimate()+80 if kind=='full' else 270):raise Budget('budget '+label)
        assert not any(q['label']==label for q in b['items'])
        assert sum(q['state']=='reserved' for q in b['items'])<2
        b['items'].append(dict(label=label,name=name,kind=kind,state='reserved',at=now(),epoch=time.time(),code=code))
        put(BOOK,b)
def settle(label,state):
    with LOCK:
        b=ledger();q=next(u for u in b['items'] if u['label']==label)
        q.update(state=state,end=now(),seconds=time.time()-q['epoch']);put(BOOK,b)
def native_source(name,end,probe=None):
    g=mesh(name)
    x=g['x']*.001;e=g['e'];tb=g['tb'];s=(ROOT/'Robot15.java').read_text(encoding='ascii')
    if probe:
        b=mesh(probe);diff=b['tb'][:,:9]-tb[:,:9]
        assert np.array_equal(e,b['e']) and np.allclose(g['axis'],b['axis']) and np.allclose(g['M'],b['M'])
        tb=np.c_[tb,diff]
        s=s.replace('// PROBE_TABLE','''m.param().set("ctrl15","0");
    for(int j=0;j<9;j++)v("a14q"+j,"tab14q"+j+"(idx14)+ctrl15*tab14q"+(10+j)+"(idx14)");
    out("SENS CONTROL ctrl15");''')
        s=s.replace('// PROBE_SOLVER','''out("SENS BEGIN");
    m.component("c").cpl().create("tot15","Integration");
    m.component("c").cpl("tot15").selection().all();
    String objective="tot15(massD*(x/1[m]+u))/tot15(massD)";
    m.study("st").create("sn","Sensitivity");
    m.study("st").feature("sn").set("gradientMethod","adjoint");
    m.study("st").feature("sn").set("gradientStep","time");
    m.study("st").feature("sn").set("pname",new String[]{"ctrl15"});
    m.study("st").feature("sn").set("initval",new String[]{"0"});
    m.study("st").feature("sn").set("scale",new String[]{"1"});
    m.study("st").feature("sn").set("optobj",objective);
    out("SENS STUDY");
    sf.create("sa15","Sensitivity");
    sf.feature("sa15").set("sensmethod","adjoint");
    sf.feature("sa15").set("sensfunc",objective);
    out("SENS SOLVER");''')
    words=[str(len(x)),str(len(e)),str(len(tb)),str(P['dt_s']),str(end)]
    words.extend('%.17g'%v for v in x.ravel());words.extend(str(int(v)) for v in e.ravel())
    words.extend('%.17g'%v for v in g['axis']);words.append(str(tb.shape[1]))
    words.extend('%.17g'%v for v in np.r_[1000*g['rho'],g['M'].ravel(),tb.ravel()])
    data=' '.join(words)
    code=s.replace('// INPUT','\n'.join('s.append("'+data[k:k+24000]+'");' for k in range(0,len(data),24000)))
    return code,tb
def raw(label):
    f=LOC/label/'batch.log'
    if not f.exists():return []
    return f.read_bytes().decode('gb18030',errors='replace').splitlines()
def summary(lines):
    steps=[]
    for line in lines:
        fields=line.replace(' out ',' ').split()
        if len(fields)==11 and fields[0].isdigit() and fields[8].isdigit() and fields[0]!='0':
            steps.append([int(fields[0]),float(fields[1])*1000,float(fields[2])*1000,int(fields[8])])
    return dict(last=steps[-1] if steps else [],reductions=[s for s in steps if s[2]<.99999],
                consecutive=all(i+1==s[0] for i,s in enumerate(steps)),version=[u for u in lines if u.startswith(('M15 VERSION','M15 LICENSE','M15 SENS','M15 START','M15 SOLVED','M15 DONE'))])
def call(label,rec):
    w=LOC/label
    for k,args in [('compile',['comsolcompile.exe','Robot15.java']),('batch',['comsolbatch.exe','-np','2','-inputfile','Robot15.class','-outputfile','run.mph'])]:
        clock_guard()
        with (w/(k+'.log')).open('wb') as stream:
            t=time.time()
            p=subprocess.Popen([str(BIN/args[0]),*args[1:]],cwd=w,stdout=stream,stderr=subprocess.STDOUT,creationflags=subprocess.CREATE_NO_WINDOW)
            log(label,k,p.pid)
            put(w/'pid.json',dict(label=label,stage=k,pid=p.pid,start=now()))
            try:
                lim=150 if k=='compile' else (600 if rec['kind']=='short' else P['deadline_s'])
                rc=p.wait(timeout=min(lim,max(.1,remain()-15)))
            except subprocess.TimeoutExpired:
                p.kill();p.wait();raise
            finally:
                put(w/'pid.json',dict(label=label,pid=p.pid,exit=now(),rc=p.returncode))
            rec[k]=[rc,round(time.time()-t,2)]
            if rc:raise RuntimeError((k,rc))
            if k=='compile':assert (w/'Robot15.class').exists()
def solve(label,name,end=.96,probe=None):
    dest=TRIAL/(label+'.json');w=LOC/label
    if dest.exists():
        r=read(dest);assert r['name']==name and r['end']==end and r['probe']==probe and r['key']==restore(name)[2]['key']
        if r['state']=='reserved':raise RuntimeError('unresolved reservation '+label)
        return r
    kind='full' if end==.96 else 'short'
    if kind=='short':assert 0<end<=.09
    code,tb=native_source(name,end,probe)
    w.mkdir(exist_ok=True,parents=True)
    sh=hashlib.sha256(code.encode('ascii')).hexdigest()
    r=dict(label=label,name=name,kind=kind,key=restore(name)[2]['key'],model=S['model'],source='COMSOL',start=now(),end=end,code=sh,
           mesh=filehash(FIXED),state='reserved',probe=probe,settings=digest([S,P,filehash(ROOT/'Robot15.java'),filehash(FIXED)]))
    reserve(label,name,kind,sh);put(dest,r)
    try:
        write(w/'Robot15.java',code);call(label,r)
        lines=raw(label)
        r.update(log_hash=filehash(w/'batch.log'),trace=summary(lines))
        imp=np.stack([np.fromstring(t[11:],sep=' ') for t in lines if t.startswith('M15 IMPORT ')])
        assert len(imp)==tb.shape[1]
        np.testing.assert_allclose(imp[:,1],tb.sum(0),rtol=1e-9,atol=1e-9)
        r.update(table_max_error=imp[:,2].max())
        assert r['table_max_error']<1e-12
        if not any(l.startswith('M15 DONE ') for l in lines):raise ValueError('no completion marker')
        data=np.stack([np.fromstring(t[9:],sep=' ') for t in lines if t.startswith('M15 DATA ')])
        node=np.stack([np.fromstring(t[9:],sep=' ') for t in lines if t.startswith('M15 NODE ')])
        g=mesh(name);n=round(end/.003)+1
        assert data.shape==(n,15) and node.shape==(n,1+3*len(g['x']))
        assert np.isfinite(data).all() and np.isfinite(node).all()
        np.testing.assert_allclose(node[:,0],np.arange(n))
        np.testing.assert_allclose(data[:,0],np.arange(n)*.003,atol=1.e-10)
        assert f"M15 MESH {len(g['x'])} {len(g['e'])}" in lines
        u=node[:,1:].reshape(n,3,-1).transpose(0,2,1)
        assert abs(u).max()<2e9 and abs(u[0]).max()==0
        pack(LOC/label/'native.npz',data=data,nm=u.astype('i4'))
        r.update(state='solved',frames=n)
    except Exception as ex:
        lines=raw(label)
        if not lines and (w/'compile.log').exists():lines=(w/'compile.log').read_bytes().decode('gb18030',errors='replace').splitlines()
        msgs=[t[:180] for t in lines if t.strip() and not t.startswith(('M15 NODE','M15 DATA','Memory:','-----')) and 'workplace' not in t and 'Users' not in t]
        r.update(state='failed',reason=repr(ex)[:200],trace=summary(lines),messages=msgs[-22:])
        traceback.print_exc()
    r.update(finish=now());put(dest,r);settle(label,r['state'])
    log('finished',label,r['state']);return read(dest)
