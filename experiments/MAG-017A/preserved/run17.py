"""Two-lane, time- and attempt-bounded MAG-017A batch. No COMSOL calls."""
from score17 import *
from mechanics import run_forward
from concurrent.futures import ThreadPoolExecutor
from threading import Lock
import argparse,traceback
RULE=read(ROOT/'rules.json');GUARD=Lock()
def exclusive():
    p=LOC/'run.lock';handle=p.open('a+b');handle.seek(0)
    if os.name=='nt':
        import msvcrt
        msvcrt.locking(handle.fileno(),msvcrt.LK_NBLCK,1)
    else:
        import fcntl
        fcntl.flock(handle,fcntl.LOCK_EX|fcntl.LOCK_NB)
    return handle
def savebook():
    book['elapsed_s']=time.time()-book['epoch']
    put(ledger,book)
def check():
    if time.time()-book['epoch']>RULE['seconds']-8:raise TimeoutError('screen clock')
def run(r):
    name=r['run_id'];t=time.time()
    with GUARD:
        check()
        ch=book['attempts']
        if name in ch:return
        if len(ch)>=RULE['charges']:raise RuntimeError('charge limit')
        ch[name]=dict(at=now(),epoch=t,stage=mode,state='running',input_id=r['input_id'])
        savebook()
    log('start',name,r['id'],r['angle1_deg'],r['angle2_deg'])
    result={k:r[k] for k in ('run_id','id','group','pair','family','mode','angle1_deg','angle2_deg','input_id')}
    result.update(status='numerical',failed=['incomplete'])
    progress=[0]
    def pulse(j,x,v,R,stats):
        progress[0]=j*STRIDE;check()
        if j%40==0:
            c=(m.mass@x[-1]+m.mb@R[-1,:,0])/m.total
            log(name,j//40,'T',np.round(c,5).tolist(),'J',round(float(stats[:,0].min()),5),
                'support',round(float(stats[-40:,5].sum()/(m.total*G0*120)),4))
    try:
        m,info=build(r)
        assert info['model_id']==pre[name]
        token=digest([info['model_id'],r['input_id'],book['version']])
        result.update(model_id=info['model_id'],cache_key=token)
        check()
        y=run_forward(m,pulse=pulse)
        raw=scratch/'raw'/(name+'.npz')
        pack(raw,compact=False,**y)
        if 'failure' in y:
            result.update(failed=['determinant'],failure_step=int(y['failure']))
        else:
            path=out/'tracks'/(name+'.npz')
            result.update(measure_result(m,y,path,check),track_sha=filehash(path))
        result['raw_sha']=filehash(raw)
    except Exception as err:
        result.update(status='timeout' if isinstance(err,TimeoutError) else 'numerical',
                      failed=[repr(err)])
        write(scratch/(name+'.err'),traceback.format_exc())
        traceback.print_exc()
    result.update(elapsed_s=time.time()-t,steps=progress[0])
    put(out/'results'/(name+'.json'),result)
    with GUARD:
        ch[name].update(state=result['status'],seconds=result['elapsed_s'],until=now(),
                        end_epoch=time.time(),steps=result['steps'],failed=result['failed'])
        savebook()
    log('finish',name,result['status'],result.get('D'),result['failed'],round(result['elapsed_s'],1))
def batch():
    global ledger,book,mode,out,scratch,pre
    arg=argparse.ArgumentParser()
    arg.add_argument('mode',choices=['front','rest','replay'])
    arg.add_argument('names',nargs='*')
    opt=arg.parse_args();mode=opt.mode
    index={r['run_id']:r for r in rows()}
    front=RULE['front']
    replay=mode=='replay'
    if replay:
        if not opt.names or any(k not in index for k in opt.names):arg.error('choose valid run_id(s)')
    elif opt.names:arg.error('use names with replay only')
    scratch=LOC if not replay else LOC/('replay-'+str(time.time_ns()))
    out=OUT if not replay else scratch/'study'
    ledger=out/'charges.json'
    pre=read(OUT/'preflight.json')['model']
    v=versions()
    if ledger.exists():
        book=read(ledger)
        assert book['version']==v and all(x['state']!='running' for x in book['attempts'].values())
    else:
        assert mode!='rest'
        book=dict(version=v,started=now(),epoch=time.time(),attempts={})
        savebook()
    if mode=='front':
        stages=[front]
    elif replay:
        stages=[list(dict.fromkeys(opt.names))]
    else:
        assert all(book['attempts'][k]['steps']==40000 and book['attempts'][k]['state'] in ('pass','physical') for k in front)
        stages=[[k for k,r in index.items() if r['mode']==u] for u in ('native','common')]
        stages=[stages[0]+stages[1],[k for k,r in index.items() if r['mode']=='paired']]
    with ThreadPoolExecutor(max_workers=RULE['parallel']) as pool:
        for stage in stages:
            list(pool.map(run,[index[k] for k in stage if k not in book['attempts']]))
            if mode=='rest':
                if not all(book['attempts'][k]['steps']==40000 for k in stage):
                    log('halt: incomplete first pass or numerical fault');break
    book['last_stage']=mode;book['last_stop']=now()
    savebook()
    log('stop',mode,len(book['attempts']),book['elapsed_s'],str(out))
if __name__=='__main__':
    with exclusive():batch()
