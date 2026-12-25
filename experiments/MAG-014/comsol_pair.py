"""Independent COMSOL 6.1 import and weak-form time integrations. No MPH exports to Git."""
from pair_geometry import *
from account import charge,ledger,exclusive
from metrics import trajectory
import subprocess
BIN=Path(os.getenv('COMSOL_ROOT',r'D:\comsol\COMSOL61\Multiphysics'))/'bin'/'win64'
def payload(tag,dt,end):
    a=load(LOC/(tag+'_gauss.npz'));x,e,tb,rho,M=[a[k] for k in ('x','e','tb','rho','M')]
    words=['%d %d %d %.10g %.10g'%(len(x),len(e),len(tb),dt,end)]
    words+=['%.17g'%v for v in x.ravel()]
    words+=list(map(str,e.ravel()))
    words+=['%.17g'%v for v in np.r_[1000*rho,M.ravel(),tb.ravel()]]
    data=' '.join(words)
    return (ROOT/'Pair14.java').read_text(encoding='ascii').replace('// INPUT','\n'.join('s.append("'+data[k:k+24000]+'");' for k in range(0,len(data),24000)))
def rawlogs(w):
    text=(w/'batch.log').read_bytes().decode('gb18030',errors='replace') if (w/'batch.log').exists() else ''
    return text.splitlines()
def summarize(w,name,r):
    rows=rawlogs(w)
    imp=[np.fromstring(t[11:],sep=' ') for t in rows if t.startswith('M14 IMPORT ')]
    assert len(imp)==9,rows[-4:]
    a=load(LOC/(r['tag']+'_gauss.npz'))
    p=read(PAIR/(r['tag']+'_mesh.json'))
    np.testing.assert_allclose(np.stack(imp)[:,1],a['tb'].sum(0),rtol=1e-10)
    assert max(v[2] for v in imp)<1e-12
    r.update(mesh=[t for t in rows if t.startswith('M14 MESH')],max_table_error=max(v[2] for v in imp),checksums=np.stack(imp)[:,1])
    if r['end']==0:
        assert 'M14 STATIC OK' in rows
        return
    out=np.array([np.fromstring(t[9:],sep=' ') for t in rows if t.startswith('M14 DATA ')])
    disp=np.array([np.fromstring(t[9:],sep=' ') for t in rows if t.startswith('M14 NODE ')])
    assert any(t.startswith('M14 DONE') for t in rows)
    assert out.shape==(round(r['end']/.003)+1,14) and len(disp)==len(out) and np.all(np.isfinite(out))
    np.testing.assert_allclose(out[:,0],np.arange(len(out))*.003,atol=1e-8)
    np.testing.assert_allclose(out[:,1]*1e6,p['mg'],rtol=2.e-5)
    np.testing.assert_allclose(out[0,5:7],np.sum(p['moment_Am2'],axis=0),rtol=2e-5)
    x=out[:,2:5]*1000/out[:,1,None];support=out[:,7]/out[:,1]/9.81
    nodes=disp[:,1:].reshape(len(disp),3,-1).transpose(0,2,1)
    assert np.all(np.isfinite(nodes)) and nodes.shape[1]==p['vertices']
    pack(PAIR/(name+'.npz'),data=out,cm=x,ratio=support,u=nodes.astype('i2' if np.max(abs(nodes))<32760 else 'i4'),
        x0=a['x']*1000,e=a['e'])
    r.update(mg=out[0,1]*1.e6,center_mm=x[0],frames=len(x),moment=out[0,5:7],dilation=np.max(abs(out[:,12:14]*1e9/np.asarray(p['device_volumes'])-1),axis=0))
    if r['end']<.959:return
    xx=x[160:,0]
    frac=out[160:320,8]/np.maximum(1.e-14,out[160:320,7])
    active=support[160:320]>.01
    sw=np.flatnonzero(np.diff((frac[active]>.5).astype(int)))+1
    q3=np.flatnonzero(active)[sw].tolist()
    r.update(D=(xx[-1]-xx[0])/4,cycles=np.diff(xx[::40]),phases=np.diff(xx[::10]).reshape(4,4).mean(0),
             support=support[160:320].mean(),switches=q3,peak_side_mm=max(abs(x[160:,2]-x[160,2])),
             valid=bool(.8<support[160:320].mean()<1.2 and max(r['dilation'])<.1))
def native(tag,label,end=0.,dt=.001):
    p=PAIR/(label+'.json');w=LOC/label
    if p.exists():
        rec=read(p)
        if rec['state']=='running':
            rec.update(state='interrupted',reason='lost native process handle, retained reservation')
            put(p,rec)
        return rec
    w.mkdir(exist_ok=True)
    source=payload(tag,dt,end)
    (w/'Pair14.java').write_text(source,encoding='ascii')
    rec=dict(id=label,tag=tag,end=end,dt=dt,source=hashlib.sha256(source.encode()).hexdigest(),state='running',started=now())
    put(p,rec)
    try:
        for key,args in [('compile',['comsolcompile.exe','Pair14.java']),('batch',['comsolbatch.exe','-np','2','-inputfile','Pair14.class','-outputfile','pair.mph'])]:
            with (w/(key+'.log')).open('wb') as file:
                t=time.perf_counter()
                child=subprocess.Popen([str(BIN/args[0]),*args[1:]],cwd=w,stdout=file,stderr=subprocess.STDOUT,creationflags=subprocess.CREATE_NO_WINDOW)
                log('native',label,key,child.pid)
                put(LOC/'native.json',dict(pid=child.pid,label=label,start=now(),command=key))
                code=child.wait()
                put(LOC/'native.json',dict(pid=child.pid,label=label,exit=now(),code=code))
                rec[key]=dict(seconds=time.perf_counter()-t,exit_code=code)
                if code:raise RuntimeError((key,code))
                if key=='compile':assert (w/'Pair14.class').exists()
        summarize(w,label,rec);rec.update(state='done',finished=now())
    except Exception as ex:
        rec.update(state='failure',finished=now(),reason=str(ex)[:600])
        msgs=rawlogs(w) or (w/'compile.log').read_bytes().decode('gb18030',errors='replace').splitlines()
        rec['messages']=[s[:300] for s in msgs if s.startswith('M14 ') or 'error' in s.lower() or 'Exception' in s or '错误' in s][-18:]
        log('native failed',label,rec['reason'])
    put(p,rec)
    return rec
def static(suffix=''):
    for tag in (SRC,A):
        r=native(tag,'import_'+tag+suffix)
        if r['state']!='done':return False
    return True
def short(suffix=''):
    return native(SRC,'pilot'+suffix,.018,.001)
def simulate(tag,label,dt):
    p=PAIR/(label+'.json')
    if p.exists():
        if read(p)['state']=='running':
            try:
                r=read(p);summarize(LOC/label,label,r)
                r.update(state='done',recovered=now());put(p,r)
            except Exception:return native(tag,label,.96,dt)
        return read(p)
    with charge(label,'COMSOL',steps=round(.96/dt),parent=tag,dt=dt) as debit:
        r=native(tag,label,.96,dt)
        debit['native_state']=r['state']
        if r['state']!='done':raise RuntimeError('native stopped '+label)
    return r
def comparison(rows):
    if len(rows)!=2 or not all(r.get('valid',False) for r in rows):return dict(valid=False)
    gain=rows[1]['D']-rows[0]['D']
    ref=read(OLD/'study/runs'/(A+'.json'))['outputs'][0]-read(OLD/'study/runs'/(SRC+'.json'))['outputs'][0]
    return dict(valid=True,delta=gain,reference=ref,same_direction=bool(gain>0),ratio=gain/ref,supported=bool(.5<=gain/ref<=1.5))
def pair():
    pilot=read(PAIR/'ready.json')
    assert pilot['passed']
    p=PAIR/'decision.json'
    if p.exists():return read(p)
    result={}
    for key,dt in [('standard',.001),('half',.0005)]:
        rows=[]
        for tag in [SRC,A]:
            try:r=simulate(tag,key+'_'+tag,dt)
            except RuntimeError:
                out=PAIR/(key+'_'+tag+'.json')
                if not out.exists():raise
                r=read(out)
            rows.append(r)
            if r['state']!='done':break
        result[key]=comparison(rows)
        if not result[key]['valid']:
            result[key]['status']='not verified'
            result[key]['states']=[r['state'] for r in rows]
            break
        if result[key]['supported']:break
    if 'half' in result and result['half']['valid']:result['increment_drift']=result['half']['delta']-result['standard']['delta']
    put(p,result);return result
if __name__=='__main__':
    with exclusive():
        if not (PAIR/'geometry.json').exists():check()
        suffix=sys.argv[1] if len(sys.argv)>1 else ''
        if static(suffix):
            pilot=short(suffix)
            put(PAIR/'ready.json',dict(passed=pilot['state']=='done',suffix=suffix,pilot=pilot['id'],time=now()))
