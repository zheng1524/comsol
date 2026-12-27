"""After a first-pass interruption, prioritize uncompleted layouts without editing the physics."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent/'preserved'))
import run17 as batch
from common import *
from tools.edge17 import expanded
from concurrent.futures import ThreadPoolExecutor
def resume():
    batch.mode='coverage'
    batch.scratch=LOC;batch.out=OUT;batch.ledger=OUT/'charges.json'
    book=batch.book=read(batch.ledger)
    assert book['version']==batch.versions()
    batch.pre=read(OUT/'preflight.json')['model']
    plan=batch.rows()
    def complete():
        return {r['id'] for r in plan+expanded() if book['attempts'].get(r['run_id'],{}).get('state') in ('pass','physical')}
    assert all(c['state']!='running' for c in book['attempts'].values())
    assert all(r['run_id'] in book['attempts'] for r in plan if r['mode']!='paired')
    pending=[r for r in plan if r['run_id'] not in book['attempts']]
    assert all(r['mode']=='paired' for r in pending)
    missing={r['id'] for r in plan}-complete()
    with ThreadPoolExecutor(2) as pool:
        list(pool.map(batch.run,[r for r in pending if r['id'] in missing]))
        need={r['id'] for r in plan}-complete()
        if need:
            log('Still missing',sorted(need));return
        log('All layouts have a complete 8T trajectory',len(complete()))
        batch.mode='paired'
        list(pool.map(batch.run,[r for r in pending if r['id'] not in missing]))
    book.update(last_stage=batch.mode,last_stop=now())
    batch.savebook()
    log('completed',len(book['attempts']),book['elapsed_s'])
if __name__=='__main__':
    with batch.exclusive():resume()
