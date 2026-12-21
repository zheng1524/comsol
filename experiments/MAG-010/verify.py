"""Offline checks of the published trajectories, gradients, constraints and ledger. No solves."""
import csv,hashlib
from PIL import Image
from lab import *
from propose import grads,groups,shift
from search10 import prior,RULE,NOISE
from compare import fem_result,describe
from batch import payload,source
from attribution import finite_shift
import gate

def same(a,b,tol=1.e-9):
    np.testing.assert_allclose(a,b,rtol=0,atol=tol)

def table(file):
    with (OUT/file).open(encoding='utf-8-sig') as f:return list(csv.DictReader(f))

def sections_check():
    p=read(OUT/'phase.json')
    d=profile(xcm('U0_0'))
    same(d,p['profile'])
    assert np.array_equal(d<0,mask().astype(bool))
    G=grads()
    g=grad9('U0_0')
    err=np.linalg.norm(G.sum(0)-g)/np.linalg.norm(g)
    assert err<1.e-7
    same(err,p['relative'],1.e-14)
    plan=read(OUT/'forecast.json')
    assert plan['version']==REV and len(plan['screen'])==4
    assert hashlib.sha256((OUT/'forecast.json').read_bytes()).hexdigest()==read(OUT/'pair_plan.json')['forecast_sha256']
    for a in plan['screen']:
        t,s=a['tags']
        same(G@(flat(params(t))-flat(params(s))),a['prediction'])
        same(sections(xcm(t)-xcm(s)),a['measured'])
    for group,rows in plan['entries'].items():
        for row in rows:
            for j,s in enumerate(('pos','neg')):
                v=np.array(row[s]['x'])
                assert row[s]['cert']['feasible']
                same(shift('U0',v),.06,1e-5)
                same(G@v,row['predictions'][j])
        if group in plan['selection']:
            assert plan['selection'][group]==np.argmax([abs(r['contrast']) for r in rows])
    for name in ('U0','H12p'):
        g=groups(name)
        same(np.sort(np.concatenate(list(g.values()))),np.arange(989))
        with np.load(OUT/'support'/(name+'_0.npz')) as b:
            w=b['influence'][g['contact']]
            assert w.sum()>=.98 and w.sum()-w.min()<.98
    for f in (OUT/'gradients').glob('*.json'):
        r=read(f)
        assert r['checkpoint_error']<1.e-9
        assert r['replay_steps']==r['force_reassemblies']==(80000 if '_dt2_' in f.name else 40000)
        assert {str(i):v for i,v in sources(np.array(r['weights'])).items()}==r['terms']
        assert len(r['g'])==989 and np.isfinite(r['g']).all()
    gate.main()
    for tag,record in read(OUT/'finite_shift.json').items():
        same(record['residual_over_change'],finite_shift(tag)['residual_over_change'])
    print('independent adjoints, signed predictions and phase tests OK',flush=True)

def solver_check():
    comparison=read(OUT/'comparison.json')
    assert read(OUT/'fem/check02.json')['state']=='completed'
    for label in ('U0_0','U0_3',read(OUT/'reserve.json')['tag']+'_half'):
        rec=read(OUT/'fem'/(label+'.json'))
        assert rec['state']=='completed' and rec['end']==.96
        mesh=read(OUT/'fem'/(rec['tag']+'_mesh.json'))
        s,info=payload(rec['tag'],rec['step'],rec['end'])
        # Rounded input mesh generation can differ by a few ulps across platforms.
        # Report that explicitly even if the numeric mass / inertia checks agree.
        if hashlib.sha256(source(s).encode()).hexdigest()!=rec['source_sha256']:
            print('WARNING: regenerated COMSOL source hash differs',label)
        same(info['volume'],mesh['volume'])
        same(info['full_inertia_mg_mm2'],comparison['input_balance'][rec['tag']]['COMSOL']['full_inertia_mg_mm2'],1.e-5)
        with np.load(OUT/'fem'/(label+'.npz')) as z:
            d=z['raw']
            assert d.shape==(321,15) and z['displacement'].shape==(321,mesh['vertices'],3)
            same(d[:,0],np.arange(321)*.003)
            same(1e6*d[:,1],mesh['mass_mg'],1e-3)
            same(d[0,5:7],mesh['signed_moment_Am2'],1e-6)
            same(d[:,2:5]*1000/d[:,1,None],z['cm'])
            assert d[:,14].max()<1.e-9 and np.abs(d[:81,7]).max()<1e-7
        r=fem_result(label)
        for k in ('steps','J','penetration','x_rel','contribution','switches','bay_peak_mm'):
            same(r[k],comparison['motions']['FEM_'+label][k])
        same(abs(r['J']-score(rec['tag'])),comparison['checks'][label]['abs_error'])
    for t in ('U0_0','U0_3','U0_0_dense','U0_3_dense'):
        same(describe(xcm(t))['J'],comparison['motions'][t]['J'])
    print('COMSOL full runs, integral checks and reference scores OK',flush=True)

def trajectory_check():
    tags=[p.stem for p in (OUT/'runs').glob('*.json')]
    tags+=['U0_0','U0_1','U0_2','U0_3','H12p_0','H12p_1']
    grids={}
    for tag in sorted(tags):
        r=read(path(tag));t=track(tag)
        key=(r['start'],'dense' if tag.endswith('_dense') else 'nominal')
        if key not in grids:grids[key]=Grid(*key)
        m=grids[key].design(params(tag))
        assert r['nsteps']==40000 and t['cm'].shape==(321,3)
        same(m.V,t['phases'])
        same(m.total,r['mg'])
        same(m.nodes,t['nodes'])
        same(m.R0,t['R'][0])
        xx=m.x0[None]+.001*t['displacement']
        cm=(np.einsum('tni,n->ti',xx,m.mass)+m.mb*t['R'][::2,0])/m.total
        same(cm,t['cm'][::2],.000501)
        a=t['cm'][:,0]
        same(np.diff(a[160::40]),r['steps'])
        same((a[-1]-a[160])/4,r['J'])
        same(sections(a).sum(),r['J'])
        if tag.endswith('_dense'):continue
        s=read(OUT/'solids'/(tag+'.json'))
        assert s['components_exterior_with_port']==1 and s['counts_gel_plus_minus_case_port']==[1]*5
        assert np.all(np.array(s['spans_0p145_mm'])<=[50,16,16]) and min(s['clearance'])>=1-1e-9
        same(sum(s['magnet_mm3']),1404,1.e-5)
        same(s['gel_0p145_mm3'],4680,.01)
    print('3D mass, CM, steps and solid evidence OK',len(tags),flush=True)

def matched():
    best=read(OUT/'selected.json')
    budget=read(OUT/'budget.json')
    rows=table('updates.csv')
    assert len(rows)==16 and budget['solver_check']['full_count']==3
    for name in ('U0','H12p'):
        for arm in 'AB':
            t=name+'_0'
            for k in range(1,5):
                p=prior(name,arm,k)
                r=read(p)
                assert r['base']==t
                if r['J'] is None:
                    assert not r['accept']
                    continue
                tag=r['tag']
                dx=flat(params(tag))-flat(params(t))
                same(r['actual'],dx)
                if p.parent.parent==OLD:g=grad9(t)
                elif arm=='B' and t=='U0_0':g=np.array([RULE['F_weight'],1.])@grads()
                else:
                    gr=read(OUT/'gradients'/(t+'_'+arm+'.json'))
                    same(gr['weights'],np.ones(F) if arm=='A' else RULE['F_weight']*(1-mask())+mask())
                    g=np.array(gr['g'])
                same(g@dx,r.get('direction_prediction',r.get('predicted')))
                same(score(tag)-score(t),r['delta'])
                assert r['certificate']['feasible']
                assert r['accept']==(read(path(tag)).get('valid',True) and r['delta']>NOISE)
                if r['accept']:t=tag
                row=next(q for q in rows if q['trial']==tag)
                same(float(row['best_J']),score(t))
                same([float(row['F']),float(row['R'])],sections(xcm(tag)))
            assert budget['arms'][name+arm]['slots']==4
            assert t==best['best'][name+arm]
            same(score(t),best['scores'][name+arm])
    dense=read(OUT/'dense.json')
    assert (dense['pair'] is None)==(max(dense['advantages'].values())<=NOISE)
    if dense['pair']:
        same([score(t+'_dense') for t in dense['pair']],dense['scores'])
    assert len(budget['shared']['probes'])==4
    assert budget['new_totals']['reverse_count']==len(list((OUT/'gradients').glob('*.json')))
    for file in ('motion.gif','arms.gif','budget.png','solvers.png','responses.png','phase.png'):
        with Image.open(OUT/file) as im:
            assert im.width>950 and im.height>500
            if file.endswith('.gif'):assert im.n_frames==81
            im.seek(im.n_frames-1);im.load()
    print('four matched arms, budgets and graphics OK')

if __name__=='__main__':
    sections_check()
    solver_check()
    trajectory_check()
    matched()
