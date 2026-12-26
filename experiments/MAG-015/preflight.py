"""Non-dynamic verification of input byte signatures, mesh, actual readings and budget."""
from queue_test import exercise
from verify import verify
from judge import *
def verify_study():
    check=read(OUT/'frozen.json')
    for k,v in check['files'].items():assert filehash(ROOT/k)==v,k
    review=exercise()
    curves=verify()
    book=ledger()
    assert sum(q['kind']=='full' for q in book['items'])<=12
    assert sum(q['kind']=='short' for q in book['items'])<=3
    assert len({q['label'] for q in book['items']})==len(book['items'])
    for job in book['items']:
        if job['state']=='reserved':continue
        r=read(TRIAL/(job['label']+'.json'))
        assert r['state']==job['state'] and r['code']==job['code']
        if r['state']=='solved':assert r['frames']==(321 if r['kind']=='full' else 31)
    for name in (OUT/'design').glob('*.json'):
        d,a,e=restore(name.stem)
        assert e['geometry']['ok']
    for p in (OUT/'plans').glob('R*_decision.json'):
        result=read(p);pred=read(p.with_name(p.name.replace('decision','prediction')))
        for s,z in zip(result['rows'],pred['candidates']):
            q=read(TRIAL/(s['label']+'.json'))
            assert pred['at']<=q['start'] and q['key']==z['key']
            np.testing.assert_allclose(np.sum(z['contributions'],axis=1),z['change'],atol=1e-10)
            if s['label']==result['accepted']:
                assert read(AUD/(s['label']+'.json'))['ok'] and s['actual'][0]>s['noise']
    return dict(queue=review,offline=curves)
if __name__=='__main__':
    a=verify_study()
    print(a['queue'],a['offline']['tracks'])
    if sys.argv[1:]==['record']:put(OUT/'preflight.json',a)
