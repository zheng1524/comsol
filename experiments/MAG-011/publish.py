"""Publish only MAG-011, then stream a fresh remote read-back into a private local Git directory."""
from common import *
import shutil,subprocess,tempfile
REPO=ROOT.parent.parent
BRANCH='experiment/random-implicit-growth-011'
LAB='experiments/MAG-011'
REMOTE='https://github.com/zheng1524/comsol.git'
def git(*args,cwd=REPO):
    return subprocess.check_output(['git',*args],cwd=cwd).decode('utf8').strip()
def guard():
    assert OUT==ROOT/'study' and not EXPLICIT and str(ROOT.relative_to(REPO).as_posix())==LAB
    assert git('branch','--show-current')==BRANCH
    assert git('remote','get-url','origin')==REMOTE and git('remote','get-url','--push','origin')==REMOTE
    assert subprocess.run(['git','merge-base','--is-ancestor',S['origin'],'HEAD'],cwd=REPO).returncode==0
    assert not any(not item.startswith(LAB+'/') for item in git('diff','--cached','--name-only').splitlines())

def readback():
    guard()
    sha=git('rev-parse','HEAD')
    assert sha==git('ls-remote','--exit-code','--heads','origin','refs/heads/'+BRANCH).split()[0]
    target=Path(tempfile.mkdtemp(prefix='readback_',dir=LOC))/'remote.git'
    git('clone','--bare','--single-branch','--no-tags','--depth=1','--filter=blob:none','--branch',BRANCH,REMOTE,str(target))
    assert git('rev-parse','HEAD',cwd=target)==sha
    a=read(OUT/'status.json')
    names=['README.md','STATUS.md','study/updates.csv','study/figures/gallery.png','study/figures/'+a['phase']+'_fixed.gif']
    checks={}
    for item in names:
        key=sha+':'+LAB+'/'+item
        b=subprocess.check_output(['git','show',key],cwd=target)
        ref=subprocess.check_output(['git','show',key],cwd=REPO)
        assert b==ref and len(b)>100
        checks[item]=hashlib.sha256(b).hexdigest()
        log('remote checked',item,len(b),checks[item][:12])
    put(LOC/('verified_'+sha+'.json'),dict(sha=sha,when=now(),SHA256=checks))
    log('verified',sha)
    return sha

def publish():
    guard()
    assert all(r['state']!='reserved' for r in read(OUT/'budget.json')['items'])
    git('add','--',LAB)
    files=git('diff','--cached','--name-only').splitlines()
    for name in files:
        assert name.startswith(LAB+'/')
        q=Path(name[len(LAB)+1:])
        assert q.suffix in {'.py','.png','.gif','.npz','.md','.csv','.json'} or q.name in {'.gitattributes','.gitignore'}
        assert len(q.parts)==1 or q.parts[0]=='study'
        assert not any(k in name.lower() for k in ['credential','token','secret','__pycache__','/local/'])
    if files:
        git('diff','--cached','--check','--',LAB)
        log(git('commit','-m','MAG-011: '+read(OUT/'status.json')['phase']+' random geometry, motion and audited updates','--',LAB)[:360])
    ps=shutil.which('pwsh') or 'powershell.exe'
    helper=Path(r'D:\workplace\.codex\Publish-ComsolRun.ps1')
    if helper.is_file():
        subprocess.run([ps,'-NoProfile','-Command',"$ErrorActionPreference='Stop'\n& 'D:\\workplace\\.codex\\Publish-ComsolRun.ps1' -RepositoryPath (Get-Location).Path"],cwd=REPO,check=True)
    else:git('push','--no-follow-tags','--set-upstream','origin',BRANCH+':'+BRANCH)
    return readback()
if __name__=='__main__':
    if 'send' in sys.argv:publish()
    elif 'readback' in sys.argv:readback()
    else:guard();log('branch and publish scope verified')
