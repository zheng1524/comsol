"""Fixed queue with one OS lock and no dynamic commands."""
from front import *
from comparison import compare
from analyze import offline
from visual import visuals
from plots import plots
from verify import check
from report import report
import subprocess,traceback
from check_plane import check as check_plane
from pilot import pilot

def stage(name):
    put(LOC/'event.json',dict(pid=os.getpid(),event=name,time=now(),model=physics))
    log('stage',name)
def publish(phase):
    if 'publish' not in sys.argv:return
    stage('publish '+phase)
    subprocess.run(['pwsh.exe','-NoProfile','-File',str(ROOT/'publish.ps1'),phase],cwd=ROOT,check=True)
def digest_run():
    return fingerprint('common geometry solid material mechanics plane metrics screen selection evolve measure solidrun adjoint front shape comparison changes')
def finalize(full):
    stage('verify before writing')
    refresh(batch(),'final' if full else 'front')
    put(OUT/'verified.json',check(full))
    report(full)
    publish('final' if full else 'front')
def remaining():
    done=OUT/'verified.json'
    if done.exists() and read(done)['stage']=='final':
        check(True);report(True);publish('final');return
    assert read(done)['stage']=='front' and read(OUT/'queue.json')['model']==digest_run()
    assert read(OUT/'queue.json')['plan_hash']==digest(batch())
    stage('remaining registered 2D proposals')
    rows=search(False)
    stage('two signed tilts on each surface')
    for angle in S['tilt_deg']:dual('3163_019',angle)
    stage('3D lineage and independent root')
    review=OUT/'additional.json'
    if not review.exists():
        pool=[q for q in rows if q['n']<32 and q['id'] not in freeze()['chosen'] and q['J']!=None]
        def priority(q):
            rr=q['runs'].values()
            return (not q['numeric'],any(a['flipped'] for a in rr),
                    any(not a['checks']['bonds'] for a in rr),max(a['air_ms'] for a in rr),-q['J'])
        extra=min(pool,key=priority)
        put(review,dict(root=extra['id'],child='3163_033',created=now(),order=[q['id'] for q in sorted(pool,key=priority)]))
    for role in ['child','root']:dual(read(review)[role])
    stage('postprocess')
    refresh(batch(),'analysis')
    offline();visuals(True);plots(True)
    finalize(True)
def main():
    mode=sys.argv[1]
    with exclusive():
        if mode=='repeat':
            assert not (B/'starts.json').exists()
            pilot();check_plane();initial();prepare()
            for tag in read(OUT/'qualified.json')['accepted']:compare(tag)
            offline();visuals(True);plots()
            mode='checkpoint'
        if mode=='checkpoint':
            put(OUT/'queue.json',dict(model=digest_run(),plan_hash=digest(batch()),seeds=S['seeds'],stop_after=120,
                fixed_tilts=4,extra_dual=2,maximum_additional_F=8,physical_budget=[30,6],formal_budget=768))
            finalize(False)
        elif mode=='resume':remaining()
        else:raise ValueError(mode)
        stage('done '+mode)
if __name__=='__main__':
    try:main()
    except BaseException as e:
        log('stopped',repr(e))
        write(LOC/'error.txt',traceback.format_exc())
        raise

