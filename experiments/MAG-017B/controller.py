"""Two independent lanes. Each fresh attempt has its own immutable validation and ID."""
from update import *
from concurrent.futures import ThreadPoolExecutor,wait,FIRST_COMPLETED

def paths(folder):return sorted((OUT/folder).glob('*.json'))

def call_job(key,name,cycles,mode):
    # One targeted retry only on an interrupted solve or a forward grid reduction.
    if name[0]=='N':
        # The original 1 ms N0a4 ended at 480.75 ms and N0a4x failed at setup.
        label='N0a4y' if key=='N0a4' else key
        r=solve(label,name,cycles*.12,mode,dt_case(name),80)
        if r['state']=='solved':analyze(r)
        return r
    # Keep the same successful nonlinear policy through a parent chain.
    guarded=any(q['name'][0]==name[0] and q['label'].endswith('x') and (TRIAL/(q['label']+'.json')).exists()
                and rec(q['label'])['state']=='solved' and not rec(q['label'])['trace']['retimed'] for q in ledger()['items'])
    if (TRIAL/(key+'.json')).exists():guarded=rec(key)['maxiter']==80
    for step,label in enumerate([key] if guarded else [key,key+'x']):
        r=solve(label,name,cycles*.12,mode,maxiter=80 if guarded or step else 48)
        tr=r['trace']
        if r['state']=='solved':
            chk=analyze(r)
            if not tr['retimed']:return r
            cause='manual grid reduced'
        elif tr['retimed']:
            cause='nonuniform grid or interpolated endpoint'
        elif not tr['last'] or tr['last'][1]>=cycles*120-1.e-5:
            return r
        else:cause='interrupted in forward solve'
        if not step and not guarded and not (OUT/'retries'/(key+'.json')).exists():
            put(OUT/'retries'/(key+'.json'),dict(label=key,next=key+'x',why=cause,changed='Newton ceiling 48 to 80, auto damping minimum 1e-7. No tolerance or physics change.',at=now()))
    return r

def endpoint(name,cycles):
    r=call_job(name+'a'+str(cycles),name,cycles,'adjoint')
    if r['state']!='solved':raise ValueError('adjoint incomplete '+r['label']+' '+r.get('reason',''))
    if r['trace']['retimed']:raise ValueError('nonuniform forward grid on retry '+r['label'])
    assert audit(r['label'])['valid'],audit(r['label'])['failed']
    return r
def attempt(tag):
    parent,scale,seq=route(tag);i=len(seq)+1
    if i>P['max_rounds']:return
    log('attempt',tag,i,'parent',parent)
    a4=endpoint(parent,4)
    a8=endpoint(parent,8)
    row=propose(tag,a4,a8)
    name=row['name']
    # Use the seal read back from disk, never a chart still in memory.
    assert pred(name)==row
    val=call_job(name+'v',name,8,'forward')
    outcome=decide(name,val)
    if outcome['numerical'] and len(seq)>0 and seq[-1]['numerical']:
        raise ValueError('two consecutive numerical failures')
    if outcome['accepted']:
        assert route(tag)[0]==name and audit(val['label'])['ok']
    else:assert route(tag)[0]==parent
    return outcome

def comparison(tag):
    if tag in ('C','D'):
        name=tag+'0'
        r=call_job(name+'v',name,8,'forward')
        if r['state']!='solved' or r['trace']['retimed']:raise ValueError('control incomplete '+name)
        return
    path=OUT/'shape_only.json';choice=OUT/'selection.json'
    if path.exists():return
    if choice.exists():name=read(choice)['name']
    else:
        options=[r for tag in 'BNR' for r in route(tag)[2] if not r['numerical'] and not r['recovery']
                 and audit(r['validation'])['ok'] and max(abs(np.array(pred(r['name'])['delta_deg'])))>=.5]
        if not options:
            log('No suitable angular control');return
        def priority(r):
            p=pred(r['name'])
            return (r['accepted'],np.linalg.norm(p['delta_deg']),abs(p['angle_mm']))
        name=max(options,key=priority)['name']
        put(choice,dict(name=name,criterion='qualified paired motion, at least 0.5 deg. Prefer accepted, then angular norm and predicted angular magnitude.',at=now()))
    p=pred(name);d=read(result_path(name));ctrl=shape_only(p)
    r=call_job(ctrl+'v',ctrl,8,'forward')
    if r['state']!='solved' or r['trace']['retimed']:raise ValueError('angular comparison incomplete '+name)
    a=audit(r['label']);D=a['values'][0]
    put(path,dict(parent=p['parent'],joint=name,control=ctrl,validation=r['label'],ok=a['ok'],failed=a['failed'],
         D_parent=p['D_parent'],D_shape=D,D_joint=d['D_trial'],shape_change=D-p['D_parent'],
         angle_on_new_shape=d['D_trial']-D,joint_change=d['D_trial']-p['D_parent'],resolution=p['resolution_mm'],
         qualified=a['ok'] and not d['numerical'] and audit(d['validation'])['ok'],at=now()))

def item_count(tag):return len(route(tag)[2])
def run_one(tag):
    try:
        if tag in 'BNR':attempt(tag)
        else:comparison(tag)
    except Budget as e:
        log('no new dispatch',tag,str(e));return 'stop'
    except Exception as e:
        traceback.print_exc()
        put(OUT/'blocked'/(tag+'.json'),dict(tag=tag,at=now(),error=str(e)[:480],stage='attempt' if tag in 'BNR' else 'control'))
        log('case paused',tag,repr(e));return 'blocked'
    path=OUT/'blocked'/(tag+'.json')
    if path.exists():
        target=OUT/'resolved'/(tag+'_'+str(int(time.time()))+'.json')
        target.parent.mkdir(exist_ok=True,parents=True);path.replace(target)
    return 'ok'

def publish(stage):
    try:
        from verify import check
        check(True)
        log('publishing',stage)
        with (LOC/'publish.log').open('ab') as fh:
            args=['powershell.exe','-NoProfile','-ExecutionPolicy','Bypass','-File',str(ROOT/'publish.ps1'),'-Stage',stage]
            ret=subprocess.run(args,cwd=ROOT,stdout=fh,stderr=subprocess.STDOUT,creationflags=subprocess.CREATE_NO_WINDOW,timeout=750)
        if ret.returncode:raise RuntimeError('publish exit '+str(ret.returncode))
    except Exception as ex:
        log('local retained. Check local/publish.log',repr(ex))
        put(LOC/'publish_error.json',dict(error=str(ex),at=now()))
def checkpoint(state,blocked,save=False,graphics=False):
    put(LOC/'status.json',dict(state=state,at=now(),pid=os.getpid(),remaining_s=remain(),blocked=sorted(blocked)))
    try:
        from progress import report
        report(state,sorted(blocked))
    except Exception:traceback.print_exc()
    if graphics:
        try:
            # Rendering is local and can be retried without another solve.
            subprocess.run([sys.executable,'-B','-u','views.py'],cwd=ROOT,check=True,creationflags=subprocess.CREATE_NO_WINDOW)
        except Exception:
            traceback.print_exc()
            put(LOC/'render_error.json',dict(at=now(),state=state))
    if save:publish(state)

def main(mode):
    from progress import verify_inputs
    recover();verify_inputs()
    blocked={p.stem for p in paths('blocked') if len(p.stem)==1}
    if mode=='resume':
        blocked={tag for tag in blocked if read(OUT/'blocked'/(tag+'.json')).get('persistent',False)}
    checkpoint('monitoring',blocked)
    stop=False
    with ThreadPoolExecutor(2) as pool:
        running={}
        def issue(tag):
            log('lane',tag)
            running[pool.submit(run_one,tag)]=tag
        def collect():
            nonlocal stop
            for job in wait(list(running),return_when=FIRST_COMPLETED).done:
                tag=running.pop(job);state=job.result()
                if state=='blocked':blocked.add(tag)
                if state=='stop':stop=True
                checkpoint('running',blocked)
        # One attempt at a time for each case. Complete the tracked pair before a free lane admits R.
        level=1 if mode=='first' else 2
        while True:
            active=set(running.values())
            if not stop:
                choices=[tag for tag in 'BN' if tag not in active|blocked and item_count(tag)<level]
                for tag in choices:
                    if len(running)<2:issue(tag)
                if mode not in ('first','two') and len(running)<2 and 'R' not in set(running.values())|blocked:
                    if item_count('R')<level and (bool(blocked & set('BN')) or all(item_count(tag)>=1 for tag in 'BN')):issue('R')
            if not running:break
            collect()
        if mode not in ('first','two') and not stop:
            checkpoint('paired',blocked,True)
            last=min((item_count(k) for k in 'BNR' if k not in blocked),default=0)
            while True:
                active=set(running.values())
                if not stop:
                    choices=sorted((tag for tag in 'RNB' if tag not in active|blocked and item_count(tag)<P['max_rounds']),key=item_count)
                    for tag in choices:
                        other=[item_count(t) for t in 'BNR' if t not in blocked]
                        if len(running)<2 and item_count(tag)<=min(other,default=4)+1:issue(tag)
                if not running:break
                collect()
                level_now=min((item_count(k) for k in 'BNR' if k not in blocked),default=0)
                if not stop and level_now>last:
                    last=level_now;checkpoint('round'+str(last),blocked,True)
            if not stop:
                for tag in 'CD':
                    if tag not in blocked:issue(tag)
                while running:collect()
            if not stop and 'S' not in blocked:
                issue('S');collect()
    if stop:
        stage='paused' if (LOC/'PAUSE').exists() or (remain()>0 and len(ledger()['items'])<P['max_launches']) else 'budget'
    elif mode in ('first','two'):stage=mode
    else:stage='complete' if not blocked else 'partial'
    checkpoint(stage,blocked,mode not in ('first','two'),True)
    log('exit',stage,sorted(blocked))

if __name__=='__main__':
    arg=sys.argv[1]
    assert arg in ('first','two','all','resume')
    with exclusive():main(arg)
