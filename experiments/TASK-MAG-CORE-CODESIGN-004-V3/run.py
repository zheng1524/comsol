"""Single controller. Rerun the command to verify and resume a completed barrier."""
import os
for key in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):
    os.environ[key]='1'
import concurrent.futures as futures
import datetime,statistics
from controls import precheck
from forward import *
from search import CFG,KS,controls,directions,zero,project,pair,update,enough,design

def sources():
    return {f.name:digest(f) for f in sorted(HOME.iterdir()) if f.suffix in ('.py','.java','.json') and f.is_file()}
def validate(recover=False):
    if (OUT/'protocol.json').exists():
        prot=read(OUT/'protocol.json')
        if prot['sources']!=sources() or prot['offline']!=digest(OUT/'offline.json'):
            raise RuntimeError('frozen implementation or parameters changed')
    for r in entries():
        d=LOC/r['attempt_id']
        if r['state']=='started':
            if not recover:raise RuntimeError('verify process before recover '+str(d))
            if not r['forward']:raise RuntimeError('native inspection pending '+str(d))
            if any(subprocess.run(['tasklist','/FI','PID eq '+p.read_text().strip(),'/NH','/FO','CSV'],
                                    stdout=subprocess.PIPE).stdout.find(b'"'+p.read_bytes().strip()+b'"')>=0 for p in d.glob('*.pid')):
                raise RuntimeError('active pid '+str(d))
            if r['engine']!=implementation() or r['input_sha']!=prepare(r['spec'])[1]['input_sha']:
                raise RuntimeError('in-flight changed')
            path=OUT/'attempts'/(r['attempt_id']+'.json')
            if (d/'batch.log').exists():
                finish(r,path,d,r.get('native_seconds',r['reserve']))
            else:close(r,path,r['reserve'],state='interrupted',message='unknown start, full reserve charged')
            continue
        if r['receipt_sha']!=hashobj({k:v for k,v in r.items() if k!='receipt_sha'}):
            raise RuntimeError('receipt '+d.name)
        for kind in ('compile','dry','run'):
            if kind in r and digest(HOME/r[kind]['log'])!=r[kind]['log_sha']: raise RuntimeError('native log changed '+d.name)
        if r['forward']:
            if r['input_sha']!=prepare(r['spec'])[1]['input_sha'] or digest(d/'job.dat')!=r['input_sha']:
                raise RuntimeError('input changed '+d.name)
            if 'trace' in r and digest(OUT/'traces'/r['trace'])!=r['trace_sha']:raise RuntimeError('trace changed')
    put(OUT/'ledger.jsonl',''.join(dump(r)+'\n' for r in entries()))
def status(phase,**info):
    rows=entries()
    record=dict(time=stamp(),phase=phase,forward=sum(r['forward'] for r in rows),seconds=spent(),**info)
    put(OUT/'status.json',record)
    print(dump(record),flush=True)
def freeze(pilots):
    protocol=dict(sources=sources(),config=CFG,full=directions(CFG['full']),short=directions(CFG['short']),
        passed={r['slot_id']:r['receipt_sha'] for r in pilots},offline=digest(OUT/'offline.json'),
        COMSOL='6.1.0.252',python=sys.version,base=CFG['source'],workers_actual=3)
    lockfile(OUT/'protocol.json',protocol)
    template=(HOME/'METHOD.md').read_text(encoding='utf8')
    doc=template+'\n\n## 正式冻结\n\n三项控制通过。正式 B 之前的协议 SHA-256 为 '+digest(OUT/'protocol.json')+'。'
    doc+='\n\n|文件|SHA-256|\n|---|---|\n'+''.join(f'|{k}|{v}|\n' for k,v in protocol['sources'].items())
    path=HOME/'FROZEN.md'
    if path.exists() and path.read_text('utf8')!=doc:raise RuntimeError('freeze text changed')
    put(path,doc)
def timing(pilots,baselines):
    times=[x['seconds'] for x in pilots[1:]+list(baselines.values())]
    # Batch baseline measured cost includes start, serial compile, solve, read, save.
    # G candidates acquire extra local cells in the core. Reserve 10% and trim whole tiers.
    estimate=1.10*statistics.mean(times)
    base=spent()
    choices=[('full',['half','fine','friction']),('full',['half','fine']),('full',['half']),('full',[]),('short',[])]
    rows=[]
    for plan,opt in choices:
        cost=base+estimate*(6*len(CFG[plan])+14+sum({'friction':6,'half':11*1.85,'fine':11*2.7}[p] for p in opt))
        rows.append(dict(plan=plan,groups=opt,forecast_s=cost))
    selected=next((r for r in rows if r['forecast_s']<=LIMIT),None)
    if selected:
        equivalent=(selected['forecast_s']-base)/estimate
        selected['remaining_wall_min_estimate']=[round(equivalent*estimate/180,1),round(equivalent*estimate/118,1)]
    return dict(plan=selected,times=times,unit=estimate,charged=base,options=rows)
def rounds(centers,labels,eps,unit):
    valid=[]; history=[]
    for index,label in enumerate(labels):
        if not enough(valid,labels[index:]):break
        part=f'T{index+1}-{label}-'
        status('training',round=index+1,label=label)
        c,specs,reject=pair(centers,label)
        jobs={part+k:v for k,v in specs.items()}
        data=batch(jobs,unit=unit)
        scores={key:data[part+key].get('S') for key in specs}
        nextg=next((s for s in labels[index+1:] if s[0]=='G'),None)
        after,items=update(centers,label,c,scores,eps,nextg)
        if c and len(scores)==6 and None not in scores.values():valid.append(label)
        record=dict(index=index+1,label=label,before=centers,c=c,rejected=reject,scores=scores,
                    epsilon=eps,details=items,after=after,nextg=nextg,valid=label in valid,
                    inputs={name:r['input_sha'] for name,r in data.items()})
        lockfile(OUT/'rounds'/(part[:-1]+'.json'),record)
        history.append(record)
        centers=after
    return dict(routes=centers,valid=valid,effective=directions(valid),planned=labels,
                complete=len(history)==len(labels),exploratory=not enough(valid,[]) or len(labels)<8,
                history_sha=hashobj(history))
def batch(jobs,unit=450.,allow_alias=False,scale=1.):
    # Serialize compiles, share no model directory. Issue one small wave at a time.
    data={};seen={};aliases={};todo=[]
    for key,spec in jobs.items():
        h=prepare(spec)[1]['input_sha']
        if allow_alias and h in seen:
            aliases[key]=seen[h];continue
        seen[h]=key
        todo.append((key,spec))
    # 15.2 GiB host with ~5.7 GiB available during preflight, leave headroom for postprocessing.
    workers=min(CFG['workers'],3)
    for offset in range(0,len(todo),workers):
        block=todo[offset:offset+workers]
        missing=sum(not any(r['slot_id']==key and r['state'] not in ('started','interrupted') for r in entries()) for key,s in block)
        room=(LIMIT-spent()-10)//max(missing,1)
        reserve=int(min(max(560,2.05*unit*scale+30),room))
        if missing and reserve<max(95,unit*scale*.7):raise RuntimeError('insufficient time to reserve complete wave')
        with futures.ThreadPoolExecutor(max_workers=workers) as pool:
            pending={key:pool.submit(forward,key,spec,reserve) for key,spec in block}
            for key,fut in pending.items():
                data[key]=fut.result()
        for key,spec in block:
            if data[key]['state']=='interrupted' and recoverable(entries(),key,data[key]['input_sha']):
                data[key]=forward(key,spec,reserve)
            if data[key]['state'] in ('model_error','compile_failed','export_failed'):
                raise RuntimeError('implementation gate '+key)
    for key,source in aliases.items():
        original=data[source]
        data[key]=dict(original,slot_id=key,alias=source)
        lockfile(OUT/'aliases'/(key+'.json'),dict(slot_id=key,alias=source,input_sha=original['input_sha'],attempt=original['attempt_id']))
    return data
def repeat(rows):
    a=rows['CTRL-P4'];b=rows['B3-A']
    if a['state']!='ok' or b['state']!='ok':raise RuntimeError('B3-A/P4 invalid')
    x=np.load(OUT/'traces'/a['trace']);y=np.load(OUT/'traces'/b['trace'])
    e=abs(a['S']-b['S'])
    limit=max(.002,.05*abs(b['S']))
    valid=e<=limit and a['input_sha']==b['input_sha'] and np.allclose(a['readback']['volume'],b['readback']['volume'])
    result=dict(delta=e,limit=limit,epsilon=max(1e-5,2*e),passed=valid,
        max_node_difference_mm=float(abs(x['field'][:,:,:2]-y['field'][:,:,:2]).max()),
        max_tilt_rad=float(abs(np.load(OUT/'traces'/a['diag'])['tilt']-np.load(OUT/'traces'/b['diag'])['tilt']).max()))
    lockfile(OUT/'repeat.json',result)
    if not valid:raise RuntimeError('repeat gate')
    return result
def execute(target):
    pre=precheck()
    freeze(pre)
    status('baseline')
    b=batch(controls(),unit=max(450,max(r['seconds'] for r in pre)))
    rpt=repeat(b)
    if any(r['state']!='ok' for r in b.values()): raise RuntimeError('invalid baseline, diagnose before training')
    path=OUT/'budget.json'
    if not path.exists():lockfile(path,timing(pre,b))
    budget=read(path)
    if not budget['plan']:
        status('baseline_only',reason='six rounds and nominal reviews exceed budget');return
    if target=='baseline':status('baseline_complete');return
    plan=budget['plan']
    centers=rounds([zero(k) for k in KS],CFG[plan['plan']],rpt['epsilon'],budget['unit'])
    lockfile(OUT/'centers.json',centers)
    tools,review,extra=project(centers['routes'])
    lockfile(OUT/'tooling.json',tools)
    lockfile(OUT/'review.json',dict(nominal=review,additional=extra))
    lockfile(OUT/'review_lock.json',{name:digest(OUT/name) for name in ['centers.json','tooling.json','review.json','protocol.json']})
    if target=='train':status('projected');return
    status('independent_review')
    nominal=batch(review,unit=budget['unit'],allow_alias=True)
    observed=statistics.mean(r['seconds'] for r in nominal.values() if 'alias' not in r)
    skipped={}
    for group,types,scale in [('half',('half',),1.85),('fine',('fine',),2.7),('friction',('low','high'),1)]:
        jobs={k:v for k,v in extra.items() if k.split('-')[-1] in types}
        missing=[k for k in jobs if not any(r['slot_id']==k for r in entries()) and not (OUT/'aliases'/(k+'.json')).exists()]
        if group not in plan['groups'] or skipped or spent()+observed*len(missing)*scale>LIMIT:
            skipped[group]='budget forecast'
            continue
        status('review_'+group)
        batch(jobs,unit=observed,allow_alias=True,scale=scale)
    put(OUT/'omitted.json',skipped)
    status('finished',omitted=skipped)
def main(target):
    with Exclusive():
        try:
            validate(target=='recover')
            execute(target)
        except BaseException as e:
            status('paused',reason=repr(e))
            raise
        finally:
            if (HOME/'report.py').exists():
                import report
                report.write()
if __name__=='__main__':
    if sys.argv[1:] not in [[v] for v in ('full','recover','baseline','train')]:raise SystemExit('full | recover | baseline | train')
    main(sys.argv[1])
