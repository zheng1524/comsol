"""Offline evidence check, requires neither full checkpoints nor any dynamics."""
from common import *
from PIL import Image
import csv

def same(a,b,tol=1.e-8):
    np.testing.assert_allclose(a,b,rtol=0,atol=tol)
def check_trial(root,r):
    d=design(r['design'])
    settings=read(ROOT/'config.json') if root.name=='original' else S
    assert r['hash']==digest([d,settings])
    p=root/'tracks'/(r['tag']+'.npz')
    if not p.exists():
        assert not r['valid'] and r['J'] is None and 'reason' in r
        return
    a=load(p)
    x=a['cm'][:,0]
    assert len(x)==r['T']*40+1
    assert all(np.isfinite(v).all() for v in a.values())
    n=a['n']
    nodes=grid([np.linspace(lo,hi,k+1) for lo,hi,k in zip(LO,HI,n)])[a['ids']]
    locations=a['displacement'].astype(float)*.001+nodes[None]+[0,S['floor_offset_mm'],0]
    same(a['mass'].sum()+S['bay_mg'],r['mg'])
    same((np.einsum('tni,n->ti',locations,a['mass'])+S['bay_mg']*a['R'][::2,0])/r['mg'],a['cm'][::2],.000501)
    i=int(a['first']);t=np.diff(x[i:]).reshape(-1,40)
    same(t.sum(1),r['cycles'])
    same(t.clip(0).sum(1),r['forward'])
    same((-t).clip(0).sum(1),r['retreat'])
    same(t.sum(1).mean(),r['J'] if i==160 else r['screen_J'])
    same(a['patch'].sum((1,2)),a['force'][:,0])
    same(a['length'].sum(1),a['force'][:,0])
    same(max(0,-a['floor'][i:].min()),r['hard_peak'])
    assert r['valid']==all(r['checks'].values())
    if r.get('prefix'):
        prev=load(root/'tracks'/(r['prefix']+'.npz'))
        for key in ('cm','R','displacement','stats'):same(prev[key],a[key][:len(prev[key])],1.e-10)
def check():
    pop=read(OUT/'population.json')
    assert len(set(v['tag'] for v in pop))==len(pop)
    selection=read(OUT/'selection.json')
    for k in ('1','2','3'):
        g=[r for r in pop if r['K']==int(k)]
        assert len([r for r in g if not r['extra']])==64
        m=selection[k];tags=m['tags']
        for r in g:
            a=read(OUT/'seeds'/(r['tag']+'.json'))
            assert a['spec']['seed']==r['seed'] and a['check']['reason']==r['reason']
            assert r['feasible']==(r['tag'] in tags)
            if r['feasible']:
                c=a['check']
                assert min(c['gaps'])>=1 and min(c['cores'])>=350-1.e-5
                assert abs(c['gel']-10400)<=52 and abs(sum(c['cores'])-2800)<=14
        if not tags:continue
        d=load(OUT/f'D{k}.npz')
        for A,v in zip([d['body'],d['core']],m['stats']):
            same(A,A.T);same(np.diag(A),0)
            assert np.min(A)>=0 and np.max(A)<=1
            if len(A)>1:same(np.quantile(A[np.triu_indices(len(A),1)],[.25,.5,.75]),v['q'])
        D=(d['body']+d['core'])/2
        chosen=[int(D.mean(1).argmin())]
        while len(chosen)<min(4,len(tags)):
            u=D[chosen].min(0);u[chosen]=-1
            chosen.append(int(u.argmax()))
        assert [tags[j] for j in chosen]==m['chosen']
        for j,(t,theta) in enumerate(zip(m['chosen'],m['angles'])):
            same(design(t)['angles'],theta)
            if k=='1':assert theta[0]//90==j
            if k=='2':assert abs((theta[0]-theta[1]+180)%360-180)//45==j
    b=read(OUT/'budget.json')
    for q in 'FR':
        same(sum(r['charged'] for r in b['items'] if r['kind']==q),b[q])
        assert b[q]<=b['limits']['FR'.index(q)]+1.e-9
    for x in b['items']:
        same(x['reserve'],x['cells']*x['steps']/1536/40000)
        assert 0<=x['charged']<=x['reserve']+1.e-10
    print('population / medoids / angles / budget OK',len(pop))
    count=0
    for root in (OUT/'original',OUT):
        for file in (root/'runs').glob('*.json'):
            check_trial(root,read(file));count+=1
    print('trajectories / CM / prefixes / normal loads OK',count)
    for p in (OUT/'decisions').glob('*.json'):
        r=read(p);t=r['tag']
        plan=read(OUT/'plans'/p.name)
        if plan['feasible']:
            base=design(r['base']);new=design(t)
            assert base['spec']==new['spec'] and base['angles']==new['angles']
            assert new['steps']==base['steps']+[plan['step']]
            same(sum(plan['by_control'].values()),plan['prediction'])
            same(sum(plan['by_phase']),r['predicted'])
            c=plan['certificate']
            assert c['feasible'] and c['min_gap']>=1. and max(c['peaks'][1:])<=.55 and c['peaks'][0]<=.65
            assert c.get('local_peak',0)<=.20001
            run=result(t)
            if run['J'] is not None:same(run['J']-result(r['base'])['J'],r['gain'])
            assert r['accepted']==(r['mode']=='joint' and run['valid'] and r['gain']>r['noise'])
            if not result(r['base'])['valid']:
                assert r['mode'] in ('body','cores','diagnostic') and not r['accepted'] and r['ratio'] is None
            if r['mode']=='joint':
                assert result(r['base'])['valid'] and plan['round'] in (2,3)
                if plan['local_open']:
                    from shape import patch_mask
                    mask=patch_mask(r['base'],np.array(base['spec']['bay']))
                    same(mask['chosen'],plan['step']['patch'])
                    same(mask['coverage'],plan['patch']['coverage'])
            for disp in plan['displacement']:
                same(disp['after']-disp['before'],disp['add_mm3']-disp['remove_mm3'])
            same(c['gel'],10400,52);same(sum(c['cores']),2800,14)
        else:assert not r['accepted']
    for p in (OUT/'gradients').glob('*.json'):
        a=read(p)
        assert a['checkpoint_error']<1e-10 and a['replay_steps']==40000
    for path in OUT.glob('direction*.json'):
        s=read(path)
        same(s['fd'],(s['plus']-s['minus'])/(2*s['step']))
        plan=read(OUT/'plans'/(s['tag']+'.json'))
        same(s['predicted'],plan['by_control']['local'] if s.get('local_only') else plan['prediction'])
        for i,(key,sig) in enumerate([('plus','pos'),('minus','neg')]):
            probe=read(OUT/'probes'/('dir_'+sig+path.stem[9:]+'.json'))
            same(s[key],(probe['cm'][320][0]-probe['cm'][160][0])/4)
            assert s['checks'][i]['feasible'] and probe['direction']==s['tag']
    if (OUT/'restart.json').exists():
        a=read(OUT/'restart.json')
        assert a['certificate']['feasible'] and result(a['tag'])['valid'] and not read(OUT/'qualified.json')['selected']
        same(a['baseline'],result(a['tag'])['J'])
    if (OUT/'updates.csv').exists():
        with open(OUT/'updates.csv',encoding='utf-8-sig') as h:rows=list(csv.DictReader(h))
        assert sorted(r['tag'] for r in rows)==sorted(p.stem for p in (OUT/'decisions').glob('*.json'))
        for row in rows:
            a=read(OUT/'decisions'/(row['tag']+'.json'))
            if a['J'] is not None:same(float(row['J_trial']),a['J'])
            assert row['accepted']==str(a['accepted'])
    if (OUT/'cycles.csv').exists():
        with open(OUT/'cycles.csv',encoding='utf-8-sig') as h:cycles=list(csv.DictReader(h))
        for row in cycles:
            same(float(row['forward_mm'])-float(row['backward_mm']),float(row['net_mm']))
            same(float(row['net_mm']),result(row['tag'])['cycles'][int(row['start_T'])-4])
    figs=list((OUT/'figures').glob('*.png'))+list((OUT/'figures').glob('*.gif'))
    for p in figs:
        with Image.open(p) as im:
            if p.suffix=='.gif':assert im.n_frames in (21,81)
            im.seek(im.n_frames-1);im.load()
    print('plans / decisions / images OK',len(figs))
if __name__=='__main__':check()
