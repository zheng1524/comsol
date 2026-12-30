"""Common paths. Only write scratch modules below MAG-018/local."""
import os,sys,csv,hashlib,shutil,json,time
from pathlib import Path
for k in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):os.environ[k]='1'
import numpy as np
BASE=Path(__file__).resolve().parent
ARCH=BASE.parent
M13=ARCH/'MAG-013';M14=ARCH/'MAG-014'
AE=ARCH/'MAG-017E-two-chains';DX=AE/'diagnosis'
TMP=BASE/'local';SRC=TMP/'src';OUT=BASE/'results';PIC=BASE/'figures'
for d in (TMP,SRC,OUT,PIC):d.mkdir(exist_ok=True,parents=True)
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
for k in ('common.py','material.py','geometry.py','solid.py','shape.py','config.json'):
    if not (SRC/k).is_file():shutil.copyfile(M14/k,SRC/k)
    assert sha(SRC/k)==sha(M14/k)
sys.path.insert(0,str(SRC))
from common import put,read,load,pack,write,digest
import shape as sh
from material import Grid
def rows(p):
    with p.open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def savecsv(p,rs):
    import io
    b=io.StringIO()
    w=csv.DictWriter(b,list(rs[0]),lineterminator='\n')
    w.writeheader();w.writerows(rs)
    write(p,b.getvalue())
def hasharray(x):
    return hashlib.sha256(np.ascontiguousarray(x).tobytes()).hexdigest()
def historic(n):
    info=read(DX/'inputs'/(n+'.json'));tag=info['tag']
    if n in ('A','O','P','Q','B'):
        z=(M13 if n in ('A','O','B') else M14)/'next_start'/tag
        rec=read(z/'manifest.json')
        pose=rec['rigid']
        assert read(z/'physics.json')==sh.CFG
        a=load(z/'material.npz')['a']
    elif n=='F':
        pose,a=historic('A')
        prefix=M14/'study/design'/tag
        rec=read(prefix.with_suffix('.json'));v=load(prefix.with_suffix('.npz'))
        assert all(rec['z'][k]==pose[k] for k in pose)
        for i in range(3):
            if str(i) in v:a[i].flat[v[f'idx{i}']]=v[str(i)]
    else:raise ValueError(n)
    assert [hasharray(x) for x in a]==rec['hashes']==info['surfaces']
    return pose,a
def oldrun(n):
    key=n+'-U120R'
    v=read(DX/'runs'/(key+'.json'));f=DX/'traces'/(key+'.csv')
    assert sha(f)==v['trace_sha']
    a=np.genfromtxt(f,names=True,delimiter=',')
    assert len(a)==321
    x=a['X_mm'];z=a['Z_mm']
    np.testing.assert_allclose([(x[-1]-x[160])/4,((z[160:]-z[160])**2).mean()],
                                [v['D4_mm'],v['drift2_mm2']],rtol=0,atol=1.e-10)
    return v,a
def stats(a,b):
    parts=sh.movement(a,b)
    return dict(parts=parts,peak=max(q['peak'] for q in parts),
        rms=float(np.sqrt(np.mean([q['rms']**2 for q in parts]))))
if __name__=='__main__':
    for k in 'OAFPQ':
        p,a=historic(k);v,_=oldrun(k)
        print(k,a.shape,round(v['D4_mm'],5),np.round(v['cycles'],3))
