"""Offline checks: solver budget, derivative provenance, actual fields and time windows."""
from handoff import *
from PIL import Image
from collections import Counter
def audit_results(final):
    b=ledger()
    assert b['F']<=14 and b['R']<=12
    assert not any(r['state']=='reserved' for r in b['items'])
    assert all(r['cells']==1536 and 0<r['charged']<=r['reserve']<=1 for r in b['items'])
    for k in 'FR':
        assert abs(sum(r['charged'] for r in b['items'] if r['kind']==k)-b[k])<1e-8
    cfg=frozen()
    assert read(OUT/'frozen.json')['registered']<=b['start']
    done=[r['label'] for r in b['items'] if r['state']=='done' and r['kind']=='F']
    results={}
    for tag in done:
        row=result(tag);d=read(path(tag))
        assert row['key']==digest([physics,d['z'],d['hashes']])
        assert d['geometry']['ok'] and abs(d['geometry']['gel']-10400)<=52 and abs(sum(d['geometry']['cores'])-2800)<=14
        assert row['ok']==all(row['checks'].values())
        t=trajectory(tag)
        a=outputs(t['cm'],t['R'],t['ratio'][160:320])
        np.testing.assert_allclose(a,row['outputs'],rtol=2e-10,atol=1e-14)
        assert abs(row['flight_ms']-t['stats'][161:,8].max())<1e-10
        np.testing.assert_allclose(t['patch'].sum((1,2)),t['ratio']*(t['mass'].sum()+t['mb'].sum())*.00981,atol=1e-7)
        results[tag]=dict(outputs=a,ok=row['ok'],issues=row['issues'])
        if tag not in BASE and '_fd' not in tag:
            p=read(PLAN/(tag+'.json'));test=read(OUT/'tests'/(tag+'.json'))
            assert p['target']==d['hashes'] and p['source']==read(path(d['parent']))['hashes']
            assert p['registered']<=min(r['start'] for r in b['items'] if r['label']==tag)
            np.testing.assert_allclose(sum(np.array(v) for v in p['parts'].values()),p['prediction'],atol=1e-10)
            assert test['eligible']==bool(row['ok'] and test['actual'][0]>cfg['noise_D'])
            assert 'D' in read(PLAN/(d['parent']+'_verified.json'))['verified']
            for k,v in zip(p['space']['columns'],p['prediction']):
                gradsig=read(OUT/'adjoint'/(p['base']+'_'+k+'.json'))
                assert gradsig['checkpoint_error']<1.e-10 and gradsig['replay_steps']==40000
        if tag in BASE or ((OUT/'tests'/(tag+'.json')).exists() and read(OUT/'tests'/(tag+'.json'))['eligible']):
            assert read(NEXT/tag/'proof.json')['hashes']==d['hashes']==hashes(restored(tag)[1])
    verified=read(PLAN/(SOURCE+'_verified.json'))
    assert 'D' in verified['verified'] and len(verified['center'])==4
    assert all(x in done for x in [*BASE,SOURCE+'_A',SOURCE+'_fdP',SOURCE+'_fdM'])
    for p in PLAN.glob('*_pair.json'):
        data1=read(p)
        assert all(data1['registered']<=min(r['start'] for r in b['items'] if r['label']==e['id']) and e['same_grid'] for e in data1['pair'])
    if final:
        h=read(NEXT/'hypothesis.json')
        assert read(NEXT/'rule.json')['frozen_hash']==digest(h)
        assert h['registered']<=min(r['start'] for r in b['items'] if r['label']==TARGET_ID+'_D')
        for t in recommendation():assert result(t)['ok'] and t in done
        for k in ['019','037']:
            with Image.open(ROOT/'figures'/('motion'+k+'.gif')) as im:assert im.n_frames==81
            for s in ['curves','design']:
                with Image.open(ROOT/'figures'/(s+k+'.png')) as im:im.verify()
    return dict(stage='final' if final else 'front',time=now(),budget=[b['F'],b['R']],physics=physics,results=results,
                verified=verified['verified'],machine_check='registered before simulation, verified field hashes, time windows, budget, provenance and independent readback')

if __name__=='__main__':print(audit_results('front' not in sys.argv)['budget'])

