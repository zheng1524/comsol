"""The E tree is separate. Reuse the original 017D work directory via MAG017D_ROOT."""
from pathlib import Path
import os, sys, json, csv, io, hashlib, datetime, time
for key in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):
    os.environ[key]='1'
import numpy as np
E=Path(__file__).resolve().parent
D=Path(os.environ['MAG017D_ROOT']).resolve()
C=E.parent/'MAG-017C'
L=E/'local'; S=E/'study'; SCREEN=S/'screen'; R=D/'local'/'runs'
JOBS=L/'jobs'; WORK=L/'maker'
sys.path.insert(0,str(D))
sys.path.insert(0,str(E))
def load_json(p):
    return json.loads(Path(p).read_text(encoding='utf-8-sig'))
def as_json(v):
    if isinstance(v,(np.generic,np.ndarray)):return v.tolist()
    if isinstance(v,Path):return str(v)
    if isinstance(v,set):return sorted(v)
    raise TypeError(type(v).__name__)
def write_text(p,s,unique=False):
    p=Path(p);p.parent.mkdir(exist_ok=True,parents=True)
    if unique:
        with p.open('x',encoding='utf8',newline='\n') as f:f.write(s);f.flush();os.fsync(f.fileno())
    else:
        tmp=p.with_suffix('.%d.tmp'%os.getpid())
        tmp.write_bytes(s.encode('utf8'));tmp.replace(p)
def dump(p,rec,unique=False):
    write_text(p,json.dumps(rec,ensure_ascii=False,indent=1,allow_nan=False,default=as_json)+'\n',unique)
def csv_file(p,rows,keys=None):
    if not rows and keys is None:return
    keys=keys or list(dict.fromkeys(k for r in rows for k in r))
    s=io.StringIO()
    w=csv.DictWriter(s,fieldnames=keys,lineterminator='\n')
    w.writeheader()
    for x in rows:
        w.writerow({k:json.dumps(v,ensure_ascii=False,default=as_json,allow_nan=False) if isinstance(v,(list,np.ndarray,dict,tuple)) else v for k,v in x.items()})
    write_text(p,s.getvalue())
def table(p):
    with Path(p).open(encoding='utf-8-sig') as f:return list(csv.DictReader(f))
def sha_file(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def now():return datetime.datetime.now().astimezone().isoformat(timespec='seconds')
def get_run(name):
    return (R if len(name)==2 else JOBS)/name
def check_core():
    assert __debug__
    from screen_batch import locked, check_inputs, LOCAL, file_sha
    from stability import policy_id
    from timing import rig_id
    import audit_run
    assert LOCAL==D/'local'
    plan=locked(LOCAL)
    assert plan['newton']=='hnlin' and plan['cores']==8
    assert sha_file(LOCAL/'plan.json')=='c407830570b69cec1815c0c2b2083d0291d6f52e7617aa76bcb5b6f87062a7b2'
    assert rig_id()==plan['signature']['fixture_id'] and policy_id()==load_json(LOCAL/'policy.json')['id']
    assert sha_file(D/'forward_window_017d.py')==sha_file(E/'recheck/forward_window_017d.py')=='5d0985772010d5aea93fbd9b2de0c305a10a64e2194db707bcad8936169f4505'
    base=LOCAL/'B0_before_window_fix'/'audit_run.py'
    assert sha_file(base)=='50f1053af66a568fa702218fcf51d1cc2f95a94cb06881ad5833dc365fdacb0a'
    assert Path(audit_run.__file__).read_bytes()==base.read_bytes().replace(b'from step_audit import inspect_steps',b'from forward_window_017d import inspect_steps')
    assert sha_file(D/'step_audit.py')=='4ea859825145c7370c941bbbeeca543e007bb5d90c9af04400e238e16163e18f'
    return plan,check_inputs(LOCAL)
