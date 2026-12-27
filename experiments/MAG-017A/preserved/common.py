"""Paths, frozen parameters and atomic evidence. Units in mechanics: mg, mm, ms."""
import os,sys,json,time,datetime,hashlib
from pathlib import Path
for k in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):os.environ[k]='1'
import numpy as np
ROOT=Path(__file__).resolve().parent
OUT=ROOT/'study'
LOC=ROOT/'local'
EXPLICIT=False
os.environ['NUMBA_CACHE_DIR']=str(LOC/'jit')
for d in [OUT,LOC]:d.mkdir(exist_ok=True,parents=True)
def read(p):return json.loads(Path(p).read_text(encoding='utf8'))
S=CFG=read(ROOT/'config.json')
def native(x):
    if isinstance(x,np.ndarray):return x.tolist()
    if isinstance(x,np.generic):return x.item()
    raise TypeError(str(type(x)))
def now():return datetime.datetime.now().astimezone().isoformat(timespec='seconds')
def log(*a):print(now(),*a,flush=True)
def write(p,text):
    p=Path(p);p.parent.mkdir(exist_ok=True,parents=True)
    z=p.with_suffix(p.suffix+'.part')
    z.write_text(text,encoding='utf8',newline='\n')
    z.replace(p)
def put(p,a):write(p,json.dumps(a,default=native,ensure_ascii=False,allow_nan=False,indent=1)+'\n')
def pack(p,compact=True,**a):
    p.parent.mkdir(exist_ok=True,parents=True)
    z=p.with_suffix('.part')
    with z.open('wb') as f:(np.savez_compressed if compact else np.savez)(f,**a)
    z.replace(p)
def load(p):
    with np.load(p,allow_pickle=False) as f:return dict(f)
def digest(a):return hashlib.sha256(json.dumps(a,default=native,sort_keys=True).encode()).hexdigest()
def grid(axes):return np.stack(np.meshgrid(*axes,indexing='ij'),axis=-1).reshape(-1,len(axes))
DIM=np.array(S['pcb_mm'])
TARGET=np.array([13200.,2800.])
H=S['geometry_pitch_mm']
LO=np.array([-1.,-1.,-13.])
HI=np.array([101.,19.,13.])
AX=[np.arange(a,b+H/2,H) for a,b in zip(LO,HI)]
X,Y,Z=AX
SH=tuple(map(len,AX))
XYZ=np.indices(SH,dtype=float).reshape(3,-1).T*H+LO

def sha(a):return hashlib.sha256(np.ascontiguousarray(a).tobytes()).hexdigest()
def filehash(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def table(k,rows):
    import csv,io
    if not rows:return
    f=io.StringIO()
    w=csv.DictWriter(f,fieldnames=list(dict.fromkeys(x for r in rows for x in r)),lineterminator='\n')
    w.writeheader()
    for r in rows:
        w.writerow({a:json.dumps(b,default=native,ensure_ascii=False) if isinstance(b,(list,dict,tuple,np.ndarray)) else b for a,b in r.items()})
    write(OUT/(k+'.csv'),f.getvalue())
