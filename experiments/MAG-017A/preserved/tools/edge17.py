"""Controlled rechecks of N17001 only. Preserve reference fields and contact, omit minute quadrature tails."""
from pathlib import Path
import sys,types,contextlib
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import bind17,run17 as batch
from common import *
from concurrent.futures import ThreadPoolExecutor
def keyrow(r,cut):
    return dict(r,run_id=r['run_id']+'_q'+str(cut))
def expanded():
    b=read(OUT/'charges.json')
    return [keyrow(next(x for x in bind17.rows() if x['run_id']==u['base']),u['cut']) for u in b.get('edge_tests',{}).values()]
def cls(cut):
    assert cut in [3,4]
    s=(ROOT/'material.py').read_text(encoding='utf8')
    a='active=V[:,:-2].sum(1)>h.prod()*1.e-6'
    assert s.count(a)==1
    source=s.replace(a,a[:-1]+str(cut))
    mod=types.ModuleType('edge_grid')
    exec(compile(source,'edge_grid.py','exec'),mod.__dict__)
    return mod.Grid,hashlib.sha256(source.encode('utf8')).hexdigest()
def rebind(r):
    u=read(OUT/'charges.json')['edge_tests'][r['run_id']]
    # Use an isolated globals dictionary, leaving all shared solver code unchanged.
    grid,signature=cls(u['cut'])
    assert signature==u['source_sha'] and u['tool_sha']==filehash(Path(__file__))
    fn=types.FunctionType(bind17.build.__code__,dict(bind17.build.__globals__,Grid=grid))
    return fn(r,False)
def perform(cut,replay=False):
    batch.scratch=LOC;batch.out=OUT;batch.ledger=OUT/'charges.json';batch.mode='edge_recheck'
    b=batch.book=read(batch.ledger)
    if not replay:
        assert b['version']==batch.versions() and all(u['state']!='running' for u in b['attempts'].values())
    chosen=[r for r in bind17.rows() if r['id']=='N17001' and (cut==4 or r['mode']=='common')]
    add=[keyrow(r,cut) for r in chosen];batch.pre={}
    todo=sum(1 for r in bind17.rows() if r['run_id'] not in b['attempts'])
    if not replay:
        assert len(b['attempts'])+len(add)+todo<=32 and all(r['run_id'] not in b['attempts'] for r in add)
        assert all(b['attempts'][r['run_id']]['state']=='numerical' for r in chosen)
        for ref,r in zip(chosen,add):
            b.setdefault('edge_tests',{})[r['run_id']]=dict(base=ref['run_id'],cut=cut,source_sha=cls(cut)[1],tool_sha=filehash(Path(__file__)))
        batch.savebook()
    else:
        batch.scratch=LOC/('edge-replay-'+str(time.time_ns()));batch.out=batch.scratch/'study'
        batch.ledger=batch.out/'charges.json'
        batch.book=dict(version=batch.versions(),started=now(),epoch=time.time(),attempts={})
    for ref,r in zip(chosen,add):
        k=r['run_id']
        if k not in b['edge_tests']:raise ValueError(k)
        m,info=rebind(r)
        batch.pre[k]=info['model_id']
        assert m.dead_volume<1.5 and m.design['angles']==[float(r['angle1_deg']),float(r['angle2_deg'])]
        info.update(threshold=10.**(-cut),omitted_raw_soft_mm3=m.dead_volume,source=b['edge_tests'][k])
        put(batch.out/'recheck_inputs'/(k+'.json'),info)
        log(k,info['core1_deg'],info['core2_deg'],m.total,m.dead_volume,len(m.cells))
    batch.build=rebind
    with ThreadPoolExecutor(2) as pool:list(pool.map(batch.run,add))
    batch.book.update(last_stage=batch.mode,last_stop=now())
    batch.savebook()
if __name__=='__main__':
    with batch.exclusive():perform(int(sys.argv[1]),'--replay' in sys.argv)
