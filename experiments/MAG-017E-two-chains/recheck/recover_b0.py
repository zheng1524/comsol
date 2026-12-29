"""Targeted offline fix for the stopped MAG-017D B0 on the original computer.
Default: preview in a disposable copy. --apply also installs the forward-only rule,
archives the original rejection and invokes the original one-shot offline recheck.
No new launch, cleanup, COMSOL or network commands.
"""
from pathlib import Path
import argparse, csv, hashlib, json, os, shutil, subprocess, sys, tempfile
HERE=Path(__file__).resolve().parent
LOG='d5823107d9a9a66b729cd958f7e8cb624c5cb625b5ca5da10ff8fb8a27fd86ba'
PLAN='c407830570b69cec1815c0c2b2083d0291d6f52e7617aa76bcb5b6f87062a7b2'
AUDIT='50f1053af66a568fa702218fcf51d1cc2f95a94cb06881ad5833dc365fdacb0a'
WINDOW='5d0985772010d5aea93fbd9b2de0c305a10a64e2194db707bcad8936169f4505'
PARSER='4ea859825145c7370c941bbbeeca543e007bb5d90c9af04400e238e16163e18f'
RULE='forward_window_017d.py'
ORIGINAL=b'from step_audit import inspect_steps'
REPLACE=b'from forward_window_017d import inspect_steps'
NEEDED=['Robot17.java','audit_mesh.npz','manifest.json','batch.log','reserved.json','process.json']
NOTICE='EXTRA_INTERNAL_STEP_AFTER_WINDOW'

def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()
def read(p):
    return json.loads(p.read_text(encoding='utf-8-sig'))
def need(ok,msg):
    if not ok:raise RuntimeError(msg)
def put(p,v):
    with p.open('x',encoding='utf-8') as f:json.dump(v,f,indent=2,allow_nan=False,ensure_ascii=False)
def call(cwd,*args):
    subprocess.run([sys.executable,'-B',*map(str,args)],cwd=cwd,check=True)
def patch_reader(p):
    old=p.read_bytes()
    need(sha(p)==AUDIT and old.count(ORIGINAL)==1,'Original audit_run.py differs; stop without overwriting')
    return old.replace(ORIGINAL,REPLACE)
def preflight(root):
    local=root/'local';run=local/'runs'/'B0'
    need(sha(HERE/RULE)==WINDOW and sha(root/'step_audit.py')==PARSER,'different window or parser version')
    need(sha(local/'plan.json')==PLAN,'wrong frozen batch plan')
    plan=read(local/'plan.json')
    need(plan['newton']=='hnlin' and plan['order']==['B0','C0','D0','N0','G0','R0','H0'],'wrong batch')
    for name,value in plan['signature']['source'].items():
        need(sha(root/name)==value,'critical file changed: '+name)
    d=read(run/'status.json')
    need(d.get('state')=='STOPPED' and d.get('phase')=='audit','not the original stopped B0')
    need(all(not (local/'runs'/c).exists() for c in plan['order'][1:]),'a later group has already started')
    need(not any((run/f).exists() for f in ('offline_correction.json','isolated.json','hold_review.json')),
         'one-time correction or isolation already recorded')
    need(not (root/RULE).exists() and not (local/'B0_before_window_fix').exists(),'previous installation or backup; inspect before proceeding')
    p=read(run/'process.json')
    need(p['rc']==0 and sha(run/'batch.log')==LOG==p['log_sha'],'not the verified original B0 log')
    old=read(run/'steps.json')
    need(old==read(run/'step_issue.json') and old['first_issue']['kind']=='incomplete_or_extra_step_count'
         and old['evidence']['records']==1201 and not any(old['first_'+k] for k in ('retiming','nlfail','tfail')),
         'rejection is not solely an extra step')
    need(all((run/f).is_file() for f in NEEDED),'missing original materials')
    return patch_reader(root/'audit_run.py')
def result(run):
    st=read(run/'status.json');s=read(run/'steps.json')
    need(st['state']=='AUDITED' and st['log_sha']==LOG and s.get('ok') and s.get('notice')==NOTICE,
         'full B0 audit did not succeed with the expected notice')
    m=read(run/'motion.json');f=read(run/'field_diagnostics.json')
    with (run/'trace.csv').open(encoding='utf-8-sig') as stream:rows=list(csv.DictReader(stream))
    need(len(rows)==1201,'incomplete motion export')
    x0,x1=(float(rows[i]['X_mm']) for i in (300,1200))
    need(abs(x1-x0-m['S6_mm'])<1e-8 and abs(sum(f['cycles_mm'])-m['S6_mm'])<1e-8,'inconsistent score')
    return dict(code='B0',run_id='B05_paired',solver_launches_during_recovery=0,
        notice=NOTICE,log_sha=LOG,window_rule_sha=WINDOW,internal_steps=s['evidence']['records'],
        output_frames=len(rows),X300_mm=x0,X1200_mm=x1,S6_mm=m['S6_mm'],cycles_mm=f['cycles_mm'],
        route=m['route'],eligible=m['eligible'],failed=m['failed'],peak_roll_deg=m['peak_roll_deg'],
        peak_side_mm=m['peak_side_mm'],**m['stability']['metrics'])
def preview(root,patched):
    # The production audit is run on copies, with local/plan and prepared arrays read only.
    with tempfile.TemporaryDirectory(prefix='mag017d_') as d:
        tmp=Path(d);trial=tmp/'runs/B0';trial.mkdir(parents=True)
        names=set(read(root/'local/plan.json')['signature']['source'])
        names.update(['step_audit.py','summarize.py','audit_run.py'])
        for name in names:
            (tmp/name).parent.mkdir(parents=True,exist_ok=True)
            shutil.copyfile(root/name,tmp/name)
        (tmp/'audit_run.py').write_bytes(patched)
        shutil.copyfile(HERE/RULE,tmp/RULE)
        for f in NEEDED:shutil.copyfile(root/'local/runs/B0'/f,trial/f)
        call(tmp,'-c',"""
import sys
from pathlib import Path
import screen_batch as b
from stability import policy_id
local=Path(sys.argv[1])
plan=b.locked(local)
b.require(b.read(local/'policy.json')['id']==policy_id(),'stability check differs')
b.finish(Path('runs/B0'),plan,b.check_inputs(local)['B0'])
""",root/'local')
        call(tmp,'summarize.py','--runs',tmp/'runs','--out',tmp/'preview')
        return result(trial)
def apply(root,patched,trial):
    local=root/'local';run=local/'runs/B0'
    need(preflight(root)==patched,'inputs changed after preview')
    backup=local/'B0_before_window_fix'
    backup.mkdir(exist_ok=False)
    for name in ('steps.json','step_issue.json','status.json','process.json','reserved.json','manifest.json'):
        shutil.copyfile(run/name,backup/name)
    shutil.copyfile(root/'audit_run.py',backup/'audit_run.py')
    put(backup/'preview.json',trial)
    # Only the new helper and one import in the unfrozen forward reader change.
    with (root/RULE).open('xb') as f:f.write((HERE/RULE).read_bytes())
    need(sha(root/RULE)==WINDOW,'copy failed')
    new=backup/'new_reader.tmp'
    new.write_bytes(patched)
    need(sha(root/'audit_run.py')==AUDIT,'the reader changed during installation')
    os.replace(new,root/'audit_run.py')
    call(root,'screen_batch.py','recheck','B0','--note',
         'Forward window audit v1: verified 1..1200 ms + one clean trailing step. Score output indices 300 and 1200. No solve.')
    final=result(run)
    need(final==trial,'preview and recheck disagree; hold for review')
    put(run/'window_recovery.json',final)
    call(root,'summarize.py')
    table=local/'report/summary.csv'
    with table.open(encoding='utf-8-sig') as f:rows=list(csv.DictReader(f))
    need(len(rows)==7 and rows[0]['code']=='B0' and rows[0]['state']=='AUDITED' and
         abs(float(rows[0]['S6_mm'])-final['S6_mm'])<1e-8 and
         all(not r['S6_mm'] for r in rows[1:]),'check report, do not relaunch')
    put(local/'report/B0_window_result.json',final)
    return final
def main():
    if not __debug__:raise RuntimeError('Do not use -O')
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--root',type=Path,required=True,help='Original source folder containing screen_batch.py and local/')
    p.add_argument('--apply',action='store_true',help='After a passing sandbox audit, back up and perform one offline recheck')
    args=p.parse_args();root=args.root.resolve()
    patched=preflight(root)
    call(HERE,'test_window.py',root)
    trial=preview(root,patched)
    print('PREVIEW',json.dumps(trial,indent=2,allow_nan=False),flush=True)
    if args.apply:
        final=apply(root,patched,trial)
        print('OFFLINE RECOVERY COMPLETE',json.dumps(final,indent=2,allow_nan=False))
        print('No new COMSOL runs. Check the motion route before any independent follow-up.')
if __name__=='__main__':main()
