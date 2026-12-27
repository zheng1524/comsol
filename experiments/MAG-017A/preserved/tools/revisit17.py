"""One final diagnostic recheck after 29 primary charges and two N17001 tests."""
from edge17 import *
from pathlib import Path
def perform_one(replay=False):
    batch.scratch=LOC;batch.out=OUT;batch.ledger=OUT/'charges.json';batch.mode='edge_recheck'
    b=batch.book=read(batch.ledger)
    base='N17004_paired';r=keyrow(next(q for q in bind17.rows() if q['run_id']==base),4)
    k=r['run_id']
    if not replay:
        assert b['version']==batch.versions() and all(u['state']!='running' for u in b['attempts'].values())
        assert all(u['run_id'] in b['attempts'] for u in bind17.rows())
        assert len(b['attempts'])==31 and k not in b['attempts'] and b['attempts'][base]['state']=='numerical'
        b['edge_tests'][k]=dict(base=base,cut=4,source_sha=cls(4)[1],tool_sha=filehash(Path(__file__).with_name('edge17.py')),
            scheduler_sha=filehash(Path(__file__)))
        batch.savebook()
    else:
        batch.scratch=LOC/('diagnostic-'+str(time.time_ns()));batch.out=batch.scratch/'study'
        batch.ledger=batch.out/'charges.json'
        batch.book=dict(version=batch.versions(),started=now(),epoch=time.time(),attempts={})
    m,info=rebind(r)
    assert m.dead_volume<1.5
    batch.pre={k:info['model_id']}
    info.update(threshold=.0001,omitted_raw_soft_mm3=m.dead_volume,source=b['edge_tests'][k])
    put(batch.out/'recheck_inputs'/(k+'.json'),info)
    batch.build=rebind;batch.run(r)
    batch.book.update(last_stage=batch.mode,last_stop=now())
    batch.savebook()
if __name__=='__main__':
    with batch.exclusive():perform_one('--replay' in sys.argv)
