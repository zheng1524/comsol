"""One idempotent transaction for each real trajectory."""
from native import *
import traceback
compiler=threading.Lock()

def implementation():
    return {k:digest(HOME/k) for k in ['Core.java','geometry.py','mesh.py','native.py','config.json','forward.py']}
def finish(rec,path,d,used):
    from evaluate import evaluate
    try:
        evidence=evaluate(d,rec['spec'],rec['slot_id'])
        info=dict(state=evidence.pop('state'),**evidence)
    except Exception as e:
        info=dict(state='export_failed',message=repr(e),trace=traceback.format_exc())
        print(info['trace'],flush=True)
    models={f.name:dict(sha=digest(f),size=f.stat().st_size) for f in d.glob('*.mph')}
    rec['models']=models
    return close(rec,path,used,**info)
def forward(slot,spec,reserve):
    data,info=prepare(spec)
    runexisting=[r for r in entries() if r['slot_id']==slot]
    if runexisting:
        old=runexisting[-1]
        if old['input_sha']!=info['input_sha'] or (old['engine']!=implementation() and not initial_binding_failure(old)):
            raise RuntimeError(slot+' altered input or implementation')
        if old['state']=='started': raise RuntimeError(slot+' requires recovery check')
        if old['state']!='interrupted' and not initial_binding_failure(old):return old
        if not recoverable(entries(),slot,info['input_sha']):return old
    library()
    with compiler:
        rec,path,d=ticket(slot,True,reserve,dict(spec=spec,engine=implementation(),**info))
        print(stamp(),rec['attempt_id'],'issued',reserve,flush=True)
        t=time.perf_counter()
        embed(d,data)
        rec['generated']=digest(d/'Core.java')
        comp=invoke(d,'compile',['comsolcompile.exe','Core.java'],min(150,reserve*.4))
        rec.update(compile=comp,cpu=comp['cpu'])
        if not (d/'Core.class').is_file() or comp['timeout']:
            rec['forward']=False
            return close(rec,path,time.perf_counter()-t,state='compile_failed')
        rec['class_sha']=digest(d/'Core.class')
        with guard: put(path,rec)
    run=invoke(d,'batch',BATCH,reserve-(time.perf_counter()-t)-5)
    rec.update(run=run,cpu=(rec['cpu'] or 0)+(run['cpu'] or 0))
    used=time.perf_counter()-t
    rec['native_seconds']=used
    with guard:put(path,rec)
    return finish(rec,path,d,used)
if __name__=='__main__':
    from search import checks
    with Exclusive():
        assert sys.argv[1:]==['P1'] and read(OUT/'offline.json')['passed']
        row=forward('CTRL-P1',checks()['CTRL-P1'],420)
        if row['state']=='ok' and not any(x['slot_id']=='READ-MPH' for x in entries()):
            reopen(next((LOC/row['attempt_id']).glob('case*.mph')))
