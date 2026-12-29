"""Seven serial launches at most. Each command can start at most one forward solve.
Control file, immutable per-case launch tokens, and separate offline review.
"""
import argparse, os, sys, shutil, subprocess, time, json, hashlib
from pathlib import Path
from prepare import ROOT, ROSTER, file_sha
from build import build, spec
from timing import rig_id
from history import review
from audit_run import audit
from summarize import case

CODES=tuple(ROSTER)
LOCAL=ROOT/'local'
CRITICAL=['timing.py','build.py','sphere.py','first.py','source/Robot17.java.in',
          'roster.json','mapper_sha.json','prepare.py','history.py','screen_batch.py',
          'motion_screen.py','stability.py','limits.json','verify_points.py','magnetic_work.py']
def read(p):return json.loads(p.read_text(encoding='utf-8-sig'))
def write(p,data,exclusive=False):
    q=p if exclusive else p.with_suffix('.tmp')
    with q.open('x' if exclusive else 'w',encoding='utf-8') as f:
        json.dump(data,f,indent=2,allow_nan=False,ensure_ascii=False)
        f.flush();os.fsync(f.fileno())
    if not exclusive:q.replace(p)
def require(ok,what):
    if not ok:raise RuntimeError(what)
def signature(local):
    return dict(source={k:file_sha(ROOT/k) for k in CRITICAL},fixture_id=rig_id(),
                inputs=file_sha(local/'prepared/inputs.json'))
def check_inputs(local):
    data=read(local/'prepared/inputs.json')
    require(data['fixture_id']==rig_id() and tuple(data['cases'])==CODES,'different inputs or rig')
    for c,d in data['cases'].items():
        p=local/'prepared'/c
        require(d['key']==ROSTER[c]['key'] and d['input_id']==ROSTER[c]['input_id'] and
          file_sha(p/'input.npz')==d['mesh'] and file_sha(p/'mapping.json')==d['record'],'bad input '+c)
    return data['cases']
def freeze(local,prior):
    require(not (local/'runs').exists(),'existing run directory')
    check_inputs(local)
    h=review(prior)
    plan=dict(signature=signature(local),cores=8,newton=h['newton'],history=h,order=list(CODES),frozen_at=time.time())
    write(local/'plan.json',plan,True)
    write(local/'plan.sha.json',dict(sha256=file_sha(local/'plan.json')),True)
    print('Frozen',plan['newton'],h['reason'],*CODES)
def locked(local):
    p=local/'plan.json'
    require(read(local/'plan.sha.json')['sha256']==file_sha(p),'plan edited')
    plan=read(p)
    require(plan['signature']==signature(local) and tuple(plan['order'])==CODES,'frozen solver or inputs changed')
    require(plan['cores']==8 and plan['newton'] in ('auto','hnlin') and plan['newton']==plan['history']['newton'],'profile mismatch')
    return plan
def status(w,state,**kw):
    write(w/'status.json',dict(state=state,at=time.time(),**kw))
    print(w.name,state,flush=True)
def next_case(local):
    unopened=[];nstop=0
    for c in CODES:
        w=local/'runs'/c
        if not w.exists():
            unopened.append(c);continue
        require(not unopened,'out of order')
        d=read(w/'status.json')
        if d['state']=='STOPPED' and (w/'isolated.json').exists():
            nstop+=1;require(nstop==1,'multiple failures, freeze study');continue
        require(d['state']=='AUDITED' and (w/'reserved.json').exists(),'blocked at '+c)
        require(d['log_sha']==file_sha(w/'batch.log'),'log changed '+c)
        audited,_,_=case(w,c,ROSTER[c],d)
        if audited['route']=='HOLD':
            require((w/'hold_review.json').exists(),'HOLD needs an evidence-backed review '+c)
            decision=read(w/'hold_review.json')
            require(decision['log_sha']==d['log_sha'] and decision['reviewed_motion']==file_sha(w/'motion.json'),
                    'evidence changed after HOLD review '+c)
    return unopened[0] if unopened else None
def bind(w,plan,rec):
    m=read(w/'manifest.json');c=w.name
    require(m['canonical'] and m['key']==rec['key'] and m['sha_table']==rec['table'] and
            m['fixture_id']==rig_id() and m['design']==c and m['angles_deg']==ROSTER[c]['angles']
            and m['newton']==plan['newton'],'model does not match plan')
    require(m['sha_java']==file_sha(w/'Robot17.java') and m['sha_audit_mesh']==file_sha(w/'audit_mesh.npz'),'changed solver input')
    return m
def finish(w,plan,rec):
    m=bind(w,plan,rec)
    token=read(w/'reserved.json');done=read(w/'process.json')
    require(token['sha_java']==m['sha_java'] and done['rc']==0 and done['log_sha']==file_sha(w/'batch.log'),'missing intact original run')
    audit(w)
    motion=read(w/'motion.json')
    require(not motion['pending'],'missing motion diagnostics')
    # These are input/export integrity issues, not locomotion outcomes.
    require(all(motion['checks'][k] for k in ('at_rest','centroid','mass','magnetization','geometry')),'input integrity')
    status(w,'AUDITED',newton=m['newton'],key=m['key'],log_sha=done['log_sha'],motion=motion['status'],seconds=done['seconds'])
    case(w,w.name,ROSTER[w.name],read(w/'status.json'))
    print('Motion route', motion['route'], motion['failed'], flush=True)
def run_one(local,code,root):
    plan=locked(local);rec=check_inputs(local)[code]
    require(next_case(local)==code,'not the next unstarted case')
    binpath=root.resolve()/'bin'/'win64'
    cc=binpath/'comsolcompile.exe';runner=binpath/'comsolbatch.exe'
    require(cc.is_file() and runner.is_file(),'COMSOL 6.1 compiler/batch missing')
    require(shutil.disk_usage(local).free>4*1024**3,'insufficient scratch space')
    p=local/'prepared'/code;w=local/'runs'/code
    # build() performs mkdir(exist_ok=False); only its owner can reach the launch code.
    build(w,spec(),p/'input.npz',p/'mapping.json',newton=plan['newton'])
    env=os.environ.copy()
    for k in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS','MKL_DYNAMIC','OMP_THREAD_LIMIT','KMP_AFFINITY'):
        env.pop(k,None)
    env.update(TEMP=str(w),TMP=str(w))
    phase='compile'
    try:
        status(w,'COMPILING')
        with (w/'compile.log').open('xb') as f:
            subprocess.run([str(cc),'Robot17.java'],stdout=f,stderr=subprocess.STDOUT,cwd=w,env=env,check=True)
        require((w/'Robot17.class').is_file(),'compiler did not produce class')
        m=bind(w,plan,rec);start=time.time()
        write(w/'reserved.json',dict(code=code,sha_java=m['sha_java'],start=start,newton=plan['newton']),True)
        phase='batch'
        status(w,'RUNNING')
        with (w/'batch.log').open('xb') as f:
            cp=subprocess.run([str(runner),'-np','8','-inputfile','Robot17.class','-outputfile','run.mph'],
                              cwd=w,stdout=f,stderr=subprocess.STDOUT,env=env)
        write(w/'process.json',dict(rc=cp.returncode,log_sha=file_sha(w/'batch.log'),seconds=time.time()-start),True)
        require(cp.returncode==0,'COMSOL nonzero exit')
        phase='audit';status(w,'CHECKING')
        finish(w,plan,rec)
    except BaseException as exc:
        status(w,'STOPPED',phase=phase,kind=type(exc).__name__,message=str(exc)[:320]);raise
def recheck(local,code,note):
    plan=locked(local);rec=check_inputs(local)[code]
    w=local/'runs'/code;d=read(w/'status.json')
    require(d['state']=='STOPPED' and d.get('phase')=='audit' and not (w/'isolated.json').exists(),'no completed failed audit')
    require(note.strip(),'document offline correction')
    write(w/'offline_correction.json',dict(previous=d,reason=note,at=time.time(),parser=file_sha(ROOT/'step_audit.py'),reader=file_sha(ROOT/'audit_run.py')),True)
    try:
        status(w,'RECHECKING')
        finish(w,plan,rec)
    except BaseException as exc:
        status(w,'STOPPED',phase='offline_review',kind=type(exc).__name__,message=str(exc)[:320]);raise
def isolate(local,code,note):
    locked(local)
    w=local/'runs'/code;d=read(w/'status.json')
    require(d['state']=='STOPPED' and d.get('phase') in ('audit','offline_review') and note.strip(),'unreviewed error')
    require(not list((local/'runs').glob('*/isolated.json')),'second failure, freeze study')
    s=read(w/'steps.json')
    require(not s['ok'] and not s['needs_offline_review'] and s['first_retiming'],'only verified individual retiming can be isolated')
    require(read(w/'process.json')['log_sha']==file_sha(w/'batch.log'),'original log changed')
    write(w/'isolated.json',dict(at=time.time(),reason=note),True)
    print('STOPPED permanently',code,'no new solve launched')
def review_hold(local,code,note):
    locked(local)
    w=local/'runs'/code;d=read(w/'status.json')
    require(d['state']=='AUDITED' and note.strip(),'unreviewable HOLD')
    audited,_,_=case(w,code,ROSTER[code],d)
    require(audited['route']=='HOLD' and d['log_sha']==file_sha(w/'batch.log'),'wrong case or changed evidence')
    write(w/'hold_review.json',dict(code=code,log_sha=d['log_sha'],reviewed_motion=file_sha(w/'motion.json'),
        note=note,at=time.time()),True)
    print('HOLD remains excluded, separate cases only. No launch.')
def main():
    if not __debug__:raise RuntimeError('checks require normal Python settings')
    a=argparse.ArgumentParser(description=__doc__)
    sub=a.add_subparsers(dest='cmd',required=True)
    p=sub.add_parser('freeze');p.add_argument('--prior',type=Path,required=True)
    p=sub.add_parser('run');p.add_argument('code',choices=CODES)
    p.add_argument('--root',type=Path,default=Path(os.environ.get('COMSOL_ROOT','.')))
    for name in ['recheck','isolate','review-hold']:
        p=sub.add_parser(name);p.add_argument('code',choices=CODES);p.add_argument('--note',required=True)
    sub.add_parser('status')
    o=a.parse_args()
    if o.cmd=='freeze':freeze(LOCAL,o.prior.resolve())
    elif o.cmd=='run':run_one(LOCAL,o.code,o.root)
    elif o.cmd=='recheck':recheck(LOCAL,o.code,o.note)
    elif o.cmd=='review-hold':review_hold(LOCAL,o.code,o.note)
    elif o.cmd=='isolate':isolate(LOCAL,o.code,o.note)
    else:
        for c in CODES:
            w=LOCAL/'runs'/c
            print(c,read(w/'status.json')['state'] if (w/'status.json').exists() else ('BLOCKED' if w.exists() else 'UNSTARTED'))
        print('next',next_case(LOCAL))
if __name__=='__main__':main()
