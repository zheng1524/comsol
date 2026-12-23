"""Paths, frozen parameters and atomic evidence. Units in mechanics: mg, mm, ms."""
import os,sys,json,time,datetime,hashlib
from pathlib import Path
for k in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):os.environ[k]='1'
import numpy as np
ROOT=Path(__file__).resolve().parent
BASE=ROOT/os.getenv('MAG011_OUT','study')
ORIGINAL=os.getenv('MAG011_ORIGINAL')=='1'
EXPLICIT=ORIGINAL or os.getenv('MAG011_EXPLICIT')=='1'
OUT=BASE/'original' if ORIGINAL else (BASE/'explicit' if EXPLICIT else BASE)
LOC=ROOT/'local'/BASE.name/('original' if ORIGINAL else ('explicit' if EXPLICIT else 'implicit'))
os.environ['NUMBA_CACHE_DIR']=str(LOC/'numba_bounded')
for d in [OUT,LOC]:d.mkdir(exist_ok=True,parents=True)
def read(p):return json.loads(Path(p).read_text(encoding='utf8'))
S=CFG=read(ROOT/'config.json')
if not ORIGINAL:
    corr=read(ROOT/'correction.json')
    S['wall_k']*=corr['normal_penalty_multiplier']
    if not EXPLICIT:S['normal_damping']='backward_velocity'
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
def design(tag):return read(BASE/'designs'/(tag+'.json'))
def result(tag):return read(OUT/'runs'/(tag+'.json'))
def track(tag):return load(OUT/'tracks'/(tag+'.npz'))
def grid(axes):return np.stack(np.meshgrid(*axes,indexing='ij'),axis=-1).reshape(-1,len(axes))
DIM=np.array(S['bay_mm']);PORT=np.array(S['window_mm'])
TARGET=np.array([13200.,2800.])
H=S['geometry_pitch_mm']
LO=np.array([-1.,-1.,-13.])
HI=np.array([101.,19.,13.])
AX=[np.arange(a,b+H/2,H) for a,b in zip(LO,HI)]
X,Y,Z=AX
SH=tuple(map(len,AX))
XYZ=np.indices(SH,dtype=float).reshape(3,-1).T*H+LO
def case_mask(p,c):
    a=p-c
    return (abs(a)<=DIM/2).all(-1), (abs(a[...,0])<3)&(abs(a[...,2])<4)&(a[...,1]<-3.25)
