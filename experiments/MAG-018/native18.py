"""Reentrant COMSOL compile/solve. Native logs stay local. Read-only paths never restart a live job."""
from mesh18 import *
import subprocess as sp, psutil, datetime, re
def stamp():return datetime.datetime.now().astimezone().isoformat(timespec='seconds')
JOB=TMP/'native';INDEX=OUT/'native';MET=OUT/'metrics';TRACE=OUT/'traces'
for d in (JOB,INDEX,MET,TRACE):d.mkdir(exist_ok=True)
def bind(level,n,root,pose,a,rig,cores=4,solver='hnlin'):
    assert re.fullmatch('[A-Za-z0-9_-]+',n) and level in ('L','H')
    w=JOB/n
    spec=dict(name=n,root=root,pose=pose,hashes=[hasharray(x) for x in a],rig=rig,cores=cores,solver=solver,
              level=level,step_ms=1,readout_ms=1,driven=2 if level=='L' else 6,end_ms=(4 if level=='L' else 8)*rig['T'])
    if (INDEX/(n+'.json')).exists():
        rec=read(INDEX/(n+'.json'))
        assert digest(rec['spec'])==digest(spec)
        if (w/'input.npz').exists() and (w/'Robot17.java').exists():
            assert sha(w/'Robot17.java')==rec['java_sha'] and rec['mesh_sha']==sha(w/'input.npz')
            return rec
    w.mkdir(exist_ok=True)
    g,meta=meshdata(root,level,pose,a)
    java=assemble(g,rig,spec['end_ms'],solver)
    path=w/'Robot17.java';path.write_bytes(java)
    pack(w/'input.npz',**g)
    rec=dict(spec=spec,meta=meta,mesh_sha=sha(w/'input.npz'),java_sha=sha(path))
    if (INDEX/(n+'.json')).exists():
        ref=read(INDEX/(n+'.json'))
        assert rec['java_sha']==ref['java_sha'] and rec['meta']['tb']==ref['meta']['tb']
    put(INDEX/(n+'.json'),rec)
    return rec
def running(w):
    if (w/'worker.json').exists():
        q=read(w/'worker.json')
        try:
            p=psutil.Process(q['pid'])
            return abs(p.create_time()-q['birth'])<.15 and p.is_running()
        except psutil.NoSuchProcess:pass
    return False
def issue(n):
    w=JOB/n;rec=read(INDEX/(n+'.json'))
    assert sha(w/'input.npz')==rec['mesh_sha'] and sha(w/'Robot17.java')==rec['java_sha']
    if (w/'exit.json').exists():return read(w/'exit.json')
    if running(w):
        # After an orchestrator update, Windows also lets us wait for the
        # existing native worker and read its true exit code without reissuing.
        mark=read(w/'worker.json')
        try:
            p=psutil.Process(mark['pid'])
            if abs(p.create_time()-mark['birth'])>.15:raise RuntimeError('worker PID mismatch')
            rc=p.wait()
        except psutil.NoSuchProcess:rc=None
        time.sleep(3)
        if (w/'exit.json').exists():return read(w/'exit.json')
        if rc is not None and not running(w):return finish(w,n,int(rc))
    if (w/'reserved.json').exists():
        if (w/'batch.log').exists() and b'M17 DONE ' in (w/'batch.log').read_bytes():
            return finish(w,n,0)
        raise RuntimeError('Previous invocation unresolved: '+n)
    home=Path(os.environ.get('COMSOL_ROOT','D:/comsol/COMSOL61/Multiphysics'))/'bin/win64'
    cc=home/'comsolcompile.exe';exe=home/'comsolbatch.exe'
    assert cc.is_file() and exe.is_file()
    env=os.environ.copy()
    for k in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS','MKL_DYNAMIC','OMP_THREAD_LIMIT','KMP_AFFINITY','NUMBA_NUM_THREADS'):env.pop(k,None)
    env.update(TEMP=str(w),TMP=str(w))
    print(stamp(),'compile',n,flush=True)
    start=time.time()
    with (w/'compile.log').open('wb') as f:
        sp.run([str(cc),'Robot17.java'],cwd=w,stdout=f,stderr=sp.STDOUT,env=env,check=True,timeout=240,creationflags=sp.CREATE_NO_WINDOW)
    assert (w/'Robot17.class').is_file()
    with (w/'reserved.json').open('x') as f:json.dump(dict(time=stamp(),epoch=time.time(),java=rec['java_sha'],compile_s=time.time()-start),f)
    with (w/'batch.log').open('xb') as f:
        proc=sp.Popen([str(exe),'-np',str(rec['spec']['cores']),'-inputfile','Robot17.class','-outputfile','job.mph'],
                   cwd=w,stdout=f,stderr=sp.STDOUT,env=env,creationflags=sp.CREATE_NO_WINDOW)
        put(w/'worker.json',dict(pid=proc.pid,birth=psutil.Process(proc.pid).create_time()))
        print(stamp(),'active',n,proc.pid,flush=True)
        rc=proc.wait()
    return finish(w,n,rc)
def finish(w,n,rc):
    res=read(w/'reserved.json')
    v=dict(name=n,start=res['time'],end=stamp(),duration_s=time.time()-res['epoch'],rc=rc,log_sha=sha(w/'batch.log'),
           compiled_s=res['compile_s'],java_sha=res['java'])
    put(w/'exit.json',v)
    print(stamp(),'finished',v,flush=True)
    return v
def screen(n,reg,root='A',level='L',cores=4,solver='hnlin'):
    p,a,geo=init(root)
    bind(level,n,root,p,a,reg,cores,solver)
    return issue(n)
if __name__=='__main__':
    assert __debug__
    n,h,x,z,T,boot,level,cores=sys.argv[1:]
    screen(n,placement(int(h),int(x),int(z),int(T),boot),level=level,cores=int(cores))
