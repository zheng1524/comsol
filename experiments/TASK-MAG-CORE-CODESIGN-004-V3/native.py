"""COMSOL one-class runner. All native invocations, including no-solve, are metered."""
import os, sys, json, hashlib, time, threading, subprocess, shutil, ctypes, datetime
from pathlib import Path
from zipfile import ZipFile
import numpy as np
from geometry import zero,design,alt,vectors,inspect
from mesh import build,integrate

HOME=Path(__file__).resolve().parent
ROOT=Path(os.getenv('COMSOL_ROOT',r'D:\comsol\COMSOL61\Multiphysics'))
BIN=ROOT/'bin/win64'
OUT=HOME/'results'
LOC=HOME/'local'
OUT.mkdir(exist_ok=True); LOC.mkdir(exist_ok=True)
LIMIT=36000
def sha(x): return hashlib.sha256(x).hexdigest()
def digest(file):
    with Path(file).open('rb') as stream:
        return hashlib.file_digest(stream,'sha256').hexdigest()
def dump(obj,pretty=False):
    def cast(o):
        if isinstance(o,np.ndarray): return o.tolist()
        if isinstance(o,np.generic): return o.item()
        raise TypeError(repr(o))
    return json.dumps(obj,ensure_ascii=False,sort_keys=True,allow_nan=False,indent=2 if pretty else None,default=cast)
def hashobj(obj): return sha(dump(obj).encode())
def read(path): return json.loads(Path(path).read_text('utf8'))
def put(path,data):
    path=Path(path)
    path.parent.mkdir(parents=True,exist_ok=True)
    tmp=path.with_suffix(path.suffix+'.tmp')
    with tmp.open('w',encoding='utf8',newline='\n') as h:
        h.write(data if isinstance(data,str) else dump(data,True)+'\n')
        h.flush(); os.fsync(h.fileno())
    os.replace(tmp,path)
def lockfile(path,data):
    if path.exists():
        if read(path)!=json.loads(dump(data)): raise RuntimeError('immutable '+str(path))
    else: put(path,data)
def stamp(): return datetime.datetime.now().astimezone().isoformat(timespec='milliseconds')
def job(d,mode='normal',accuracy='nominal'):
    return dict(design=d,strip=mode=='strip',mu={'free':0.,'low':.18,'high':.55}.get(mode,.35),
        B=0. if mode=='dark' else .0001 if mode=='strip' else .0045,
        fine=accuracy=='fine',dt=.00001 if mode=='strip' else .0005 if accuracy=='half' else .001,
        output=.00001 if mode=='strip' else .002,end=.001 if mode=='strip' else .96)
def baseline(k,a=False):
    return design(dict(zero(k),n=alt(k) if a else [0]*k))
def payload(spec,m,dry=False,mask=False):
    d=spec['design']
    vec=vectors(d) if not mask else np.zeros((d['k'],2))
    data=[str(int(dry)),str(int(spec['strip'])),str(d['k']),str(len(m['nodes']))]
    def xy(arr): return ['%.16g %.16g'%(x*.001,y*.001) for x,y in arr]
    data+=xy(m['nodes'])+['%.16g %.16g'%tuple(t) for t in vec]
    data+=list(map(str,[spec['mu'],d['z'][2],spec['B'],spec['dt'],spec['output'],spec['end'],.003]))
    data+=list(map(str,[len(m['points']),len(m['id']),m['nx']]))+xy(m['points'])
    data+=['%d %d %d %d %d'%(*a,b) for a,b in zip(m['cells'],m['id'])]
    data+=['%d %d'%tuple(a) for a in m['edges'][:m['nx']]]
    return ('\n'.join(data)+'\n').encode('ascii')

from functools import lru_cache
@lru_cache(320)
def checked(key):
    raw=json.loads(key); d=dict(raw['d'],n=[0]*raw['d']['k'])
    clearance=inspect(d)
    m=build(d,raw['fine'],raw['strip'])
    return m,clearance
def prepare(spec):
    d=spec['design']
    m,c=checked(dump(dict(d={k:v for k,v in d.items() if k!='n'},fine=spec['fine'],strip=spec['strip'])))
    integral,_=integrate(d,m)
    data=payload(spec,m)
    masked=sha(payload(spec,m,mask=True))
    return data,dict(input_sha=sha(data),geom_sha=masked,minJac=m['minJac'],cover=c['cover'],
                     nx=m['nx'],ny=m['ny'],mesh=integral,dof=len(m['nodes'])*2+len(m['points']))
def whitelist(a,b):
    pa,ia=prepare(a); pb,ib=prepare(b)
    if ia['geom_sha']!=ib['geom_sha'] or (a['design']['n']!=b['design']['n'])!=(pa!=pb):
        raise RuntimeError('nonmagnetic inputs differ or direction not applied')
    return ia['geom_sha']
def cpu(proc):
    if os.name!='nt': return None
    times=[ctypes.c_ulonglong() for _ in range(4)]
    if ctypes.windll.kernel32.GetProcessTimes(ctypes.c_void_p(int(proc._handle)),*[ctypes.byref(t) for t in times]):
        return (times[2].value+times[3].value)/1e7
    return None
def invoke(d,tag,args,timeout):
    t=time.perf_counter()
    file=d/(tag+'.log')
    with file.open('xb') as stream:
        proc=subprocess.Popen([str(BIN/args[0]),*args[1:]],cwd=d,stdout=stream,stderr=subprocess.STDOUT,
                              creationflags=getattr(subprocess,'CREATE_NO_WINDOW',0))
        put(d/(tag+'.pid'),str(proc.pid))
        expired=False
        try: proc.wait(timeout=max(.1,timeout-2))
        except subprocess.TimeoutExpired:
            expired=True; proc.kill(); proc.wait()
        elapsed=time.perf_counter()-t
        return dict(elapsed=elapsed,cpu=cpu(proc),timeout=expired,code=proc.returncode,pid=proc.pid,
                    log=str(file.relative_to(HOME)),log_sha=digest(file))
BATCH=['comsolbatch.exe','-np','1','-inputfile','Core.class','-outputfile','case.mph']
guard=threading.RLock()
holds={}
def entries():
    return [read(f) for f in sorted((OUT/'attempts').glob('*.json'))]
def spent():
    return sum(x.get('seconds',x['reserve']) for x in entries())
def admit(rows,seconds,forward):
    if forward and sum(x['forward'] for x in rows)>=100: raise RuntimeError('100 limit')
    if sum(x.get('seconds',x['reserve']) for x in rows)+seconds>LIMIT: raise RuntimeError('36000 limit')
def initial_binding_failure(r):
    return (r['attempt_id']=='003-CTRL-P1' and r['state']=='model_error' and
            r.get('frames')==0 and r.get('internal_steps')==0 and '变量: pr4' in r.get('message',''))
def recoverable(rows,slot,input_sha):
    saved=[r for r in rows if r['slot_id']==slot]
    return bool(saved and all((r['state']=='interrupted' or initial_binding_failure(r)) and r['input_sha']==input_sha for r in saved)
                and not any(r.get('recovery') for r in rows))
def ticket(slot,forward,reserve,fields):
    with guard:
        rows=entries()
        if any(x['slot_id']==slot and x['state']!='interrupted' and not initial_binding_failure(x) for x in rows):
            raise RuntimeError('duplicate '+slot)
        if forward and any(x['slot_id']==slot for x in rows):
            if not recoverable(rows,slot,fields['input_sha']): raise RuntimeError('reserve or input mismatch')
            fields['recovery']=True
        admit(rows,reserve,forward)
        aid=f'{len(rows)+1:03d}-{slot}'
        rec=dict(slot_id=slot,attempt_id=aid,start=stamp(),forward=forward,reserve=reserve,state='started',**fields)
        path=OUT/'attempts'/(aid+'.json')
        if path.exists(): raise RuntimeError('ID collision')
        put(path,rec)
        d=LOC/aid;d.mkdir()
        put(d/'issued.json',rec)
        return rec,path,d
def close(rec,path,elapsed,**info):
    with guard:
        rec.update(end=stamp(),seconds=elapsed,**info)
        rec['receipt_sha']=hashobj(rec)
        put(path,rec)
        put(OUT/'ledger.jsonl',''.join(dump(r)+'\n' for r in entries()))
        print(rec['attempt_id'],rec['state'],round(elapsed,2),'s',rec.get('message',''),flush=True)
    return rec
def library():
    ok=[r for r in entries() if r['slot_id'].startswith('SETUP') and r['state']=='checked' and r['java']==digest(HOME/'Core.java')]
    if not ok: raise RuntimeError('need setup')
    file=LOC/ok[-1]['attempt_id']/'Core.class'
    if digest(file)!=ok[-1]['class_sha']: raise RuntimeError('class changed')
    return file
def embed(d,data):
    code=(HOME/'Core.java').read_text('ascii')
    steps='\n'.join('    s.append('+json.dumps(data[i:i+12000].decode('ascii'))+');' for i in range(0,len(data),12000))
    (d/'Core.java').write_text(code.replace('    // EMBED_ASCII',steps),'ascii')
    (d/'job.dat').write_bytes(data)
def setup():
    spec=job(baseline(3,True))
    data,info=prepare(spec)
    num=sum(not x['forward'] for x in entries())
    r,path,d=ticket(f'SETUP-{num+1}',False,300,dict(java=digest(HOME/'Core.java'),spec=spec,**info))
    t=time.perf_counter()
    embed(d,b'1'+data[1:])
    comp=invoke(d,'compile',['comsolcompile.exe','Core.java'],120)
    ok=(d/'Core.class').exists()
    info=dict(compile=comp,cpu=comp['cpu'])
    if ok:
        info['class_sha']=digest(d/'Core.class')
        run=invoke(d,'dry',BATCH,165)
        info['dry']=run
        info['cpu']=(comp['cpu'] or 0)+(run['cpu'] or 0)
        lines=(d/'dry.log').read_bytes().decode('gb18030','replace').splitlines()
        info['evidence']=[s for s in lines if s.startswith('V4 ')]
        print(info['evidence'])
        ok=any(s.startswith('V4 DRY ') for s in lines)
    close(r,path,time.perf_counter()-t,state='checked' if ok else 'setup_failed',**info)
    if not ok: raise RuntimeError(str(d))
def reopen(original):
    def blocks(f):
        with ZipFile(f) as z:
            return {s:sha(z.read(s)) for s in z.namelist() if s.startswith('solution') and s.endswith('.mphbin')}
    r,path,d=ticket('READ-MPH',False,160,dict(original=str(original.relative_to(HOME)),mph_sha=digest(original)))
    t=time.perf_counter()
    run=invoke(d,'reopen',['comsolbatch.exe','-np','1','-inputfile',str(original),'-outputfile','read.mph','-norun'],154)
    a=blocks(original)
    ok=(d/'read.mph').exists() and bool(a) and blocks(d/'read.mph')==a
    close(r,path,time.perf_counter()-t,state='checked' if ok else 'reopen_failed',cpu=run['cpu'],run=run,blocks=a)
    return ok
class Exclusive:
    def __enter__(self):
        import msvcrt
        self.handle=(LOC/'scheduler.lock').open('a+b')
        self.handle.seek(0); msvcrt.locking(self.handle.fileno(),msvcrt.LK_NBLCK,1)
        return self
    def __exit__(self,*args): self.handle.close()
if __name__=='__main__':
    if sys.argv[1:]!=['setup']: raise SystemExit('use native.py setup')
    with Exclusive(): setup()
