"""Check the small evidence bundle without running any forward simulations."""
import csv,numpy as np
from PIL import Image
from mapping import (Grid,CFG,SEEDS,flat,zero,OUT,read,centers,rows,bernstein)
from trials import qload
import implicit_reference as oracle

def data(name):
    with (OUT/name).open(encoding='utf-8-sig') as f:return list(csv.DictReader(f))
def same(x,y,tol=1.e-10):
    np.testing.assert_allclose(x,y,atol=tol,rtol=0)

def verify():
    assert SEEDS==oracle.SEEDS and CFG==oracle.CFG
    b=read(OUT/'budget.json')
    runs={p.stem:read(p) for p in (OUT/'runs').glob('*.json')}
    assert b['completed']==len(runs)==len(data('runs.csv'))<=20
    assert sorted(sum(b['groups'].values(),[]))==sorted(runs)
    assert len(b['groups']['proposal'])==4 and b['full_steps']==40000*len(runs)
    assert b['replay_steps']==b['force_reassemblies']==40000*len(b['adjoints'])
    assert len(b['adjoints'])==4
    hard=read(OUT/'hard_check.json')
    assert hard['rollback'] and not hard['L11p_left_010']['feasible']
    same(hard['L11p_left_010']['cover_mm'][1],.9446018543724955,1.e-7)
    for name in SEEDS:
        g=SEEDS[name]
        assert hard[name]['feasible']
        same(rows(g),oracle.rows(g),0)
        same(centers(g),oracle.centers(g),0)
        same(flat(zero(g)),np.zeros(989),0)
    s=np.linspace(0,1,941)
    same(bernstein(s),oracle.bernstein(s),0)
    def params(t):return qload(OUT/'designs'/(t+'.json'))
    for name,level in sorted(set((r['start'],r['level']) for r in runs.values())):
        m=Grid(name,level)
        assert (m.K!=oracle.kernel(m.P,m.g)).nnz==0
        same(m.e0,oracle.envelope0(m.P,m.g),0)
        for tag,r in sorted(runs.items()):
            if (r['start'],r['level'])!=(name,level):continue
            assert r['status']=='complete' and r['nsteps']==40000
            assert r['dt_ms']==.024 and r['lumped_min']>0
            q=params(tag)
            assert list(map(len,q.values()))==[931,26,26,6]
            m.design(q)
            with np.load(OUT/'tracks'/(tag+'.npz')) as d:
                assert all(np.isfinite(d[k]).all() for k in d)
                same(d['phases'],m.V,1e-11)
                same(d['offset'],m.offset)
                same(d['nodes'],m.nodes)
                same(d['R'][0],m.R0)
                same(r['mg'],m.total)
                cm=d['cm'][:,0]
                assert len(cm)==321 and d['displacement'].shape==(161,len(m.nodes),3)
                same(np.diff(cm[160::40]),r['steps'])
                same((cm[-1]-cm[160])/4,r['J'])
                xr=d['nodes'][:,0]+d['offset'][0]+.001*d['displacement'][:,:,0]
                same((xr@m.mass+m.mb*d['R'][::2,0,0])/m.total,cm[::2],.000501)
                same(d['stats'][:,0].min(),r['det_min'])
                assert r['det_min']>.5 and r['det_max']<1.6 and r['ortho_err']<1e-9
                assert abs(r['support_ratio']-1)<.005
        del m
        print('trajectory, weights and COM OK',name,level,flush=True)
    dr=read(OUT/'directions.json')
    same(dr['repeat'],abs(runs['U0_repeat']['J']-runs['U0_0']['J']))
    assert {r['group'] for r in dr['checks']}=={'gel','side','mmc','pose'}
    assert np.linalg.matrix_rank(np.array([r['tangent'] for r in dr['checks']]))==4
    gu=read(OUT/'gradients/U0_0.json')['g']
    for r in dr['checks']:
        a,z=r['tags']
        same((runs[a]['J']-runs[z]['J'])/(2*r['h']),r['fd'])
        same(np.dot(gu,r['tangent']),r['adjoint'])
        assert r['state']=='ok' and r['error']<=.2 and abs(r['signal'])>10*dr['noise']
        assert r[a]['feasible'] and r[z]['feasible']
    chosen=read(OUT/'chosen.json')
    for name,n in [('U0',3),('H12p',1)]:
        base=f'{name}_0'
        for i in range(1,n+1):
            tag=f'{name}_{i}'
            rec=read(OUT/'updates'/(tag+'.json'))
            r=runs[tag]
            assert rec['base']==base and rec['certificate']['feasible']
            change=flat(params(tag))-flat(params(base))
            same(change,rec['actual'])
            g=read(OUT/'gradients'/(base+'.json'))
            assert g['checkpoint_error']<1e-10
            same(np.dot(g['g'],change),rec['predicted'])
            same(r['J']-runs[base]['J'],rec['delta'])
            assert rec['accept']==(rec['delta']>rec['noise'] and r['occupied_pen_mm']<.25 and
                r['min_rigid_vertical']>0 and r['min_port_center_mm']>0)
            c=read(OUT/'solids.json')['checks'][tag]
            assert abs(c['gel_0p145_mm3']-4680)<.01 and min(c['clearance'])>=1
            if rec['accept']:base=tag
        assert chosen[name]==base
        with Image.open(OUT/(name+'.png')) as im:
            assert im.size[1]>1800
            im.verify()
    for flag in ('refinement','regularization'):
        pair=read(OUT/(flag+'.json'))
        a,z=pair['first'],pair['last']
        same(flat(params(a)),flat(params('U0_0')),0)
        same(flat(params(z)),flat(params(chosen['comparison'])),0)
        same(pair['delta'],runs[z]['J']-runs[a]['J'])
    assert len(data('residuals.csv'))==16 and len(data('steps.csv'))==6
    assert len(data('face_changes.csv'))==24 and len(data('derivatives.csv'))==4
    cap=read(OUT/'capacity.json')
    for name in ['U0','H12p']:
        r=cap[name]
        assert r['nominal']==989 and r['tangent']==987
        assert len(r['coverage'])==24 and min(r['coverage'].values())>.99
        for key in ('normal','points','cells'):
            spec=np.array(r[key]['singular_values_normalized'])
            assert len(spec)==987 and np.all(np.diff(spec)<=0)
            assert r[key]['after'][1]==np.count_nonzero(spec>.001)
    unprojected=read(OUT/'unprojected.json')
    assert unprojected['H12p_1']['cover_mm'][0]<1 and unprojected['U0_2']['spans_mm'][2]>16
    wall=read(OUT/'wall.json')['heights_mm']
    assert len(wall)==10 and all(r['min_case']>0 for r in wall.values())
    assert len(read(OUT/'wall_switches_40.json'))==4
    assert abs(b['short_gradient']['adjoint']-b['short_gradient']['centered'])<1.e-7
    assert all(r['components_exterior_with_port']==1 and r['counts_gel_plus_minus_case_port']==[1]*5
               for r in read(OUT/'solids.json')['checks'].values())
    for r in data('residuals.csv'):
        if r['interpret']=='ok':
            assert float(r['coverage'])>=.95 and float(r['outside_mm'])>float(r['floor_mm'])
            same(float(r['outside_mm'])/float(r['rms_mm']),float(r['ratio']))
    with Image.open(OUT/'motion.gif') as im:
        assert im.n_frames==81
        im.seek(80)
        im.load()
    print('OK',len(runs),'full runs, 4 gradients, 4 paired probes, 4 decisions, 2 controls, 16 shape audits, 81 frames')
if __name__=='__main__':verify()
