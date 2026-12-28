"""Recompute metrics, step and launch counts, proposal and trust decision without starting COMSOL."""
from benchmark import *
from dry_test import test
def close(x,y,tol=1e-10):np.testing.assert_allclose(x,y,rtol=0,atol=tol)
def score(label):
    a=audit(label);t=evidence(label)
    frame=t['data']
    x=frame[:,2:5]/frame[:,1,None]*1000
    close(x,t['cm'])
    close(frame[:,0],np.arange(len(x))*.003)
    if len(x)==81:assert 'S6' not in a;return
    assert x.shape==(321,3) and len(x[80:])==241
    v=x[80::40]
    dx=np.diff(v[:,0]);side=np.diff(v[:,2])
    s=x[320,0]-x[80,0]
    close([s,dx.sum(),dx.mean(),dx[-2:].mean()],[a['S6'],a['S6'],a['D6'],a['Dlast2']])
    close(dx,a['cycles']);close(side,a['drift'])
    assert a['tests']['net']==bool((dx[-4:]>0).all())
    assert a['tests']['flight']==(not np.any((t['ratio'][80:-1]<=1e-8)&(t['ratio'][81:]<=1e-8)))
    close(np.diff(x[80::10,0]),np.ravel(a['quarters_mm']))
    close(a['startup']['peak_side_mm'],abs(x[80:161,2]-x[80,2]).max())

def proposal_check(p,local):
    assert p['name']=='B2' and p['parent']=='B1'
    h0=read(HIST/'B1.json')
    assert p['gradient_sha']==filehash(HIST/'B1.json') and p['patch_sha']==filehash(OUT/'patches/B2.npz')
    a,b=restore('B1'),restore('B2')
    assert p['parent_key']==a[2]['key'] and p['key']==b[2]['key']
    weights=np.array([k['a'] for k in p['allocation']]);c=np.array([k['c'] for k in p['allocation']])
    close(weights,p['delta']*c/np.linalg.norm(c))
    close(weights@weights,p['delta']**2)
    turn=np.array(b[0]['angles'])-a[0]['angles']
    close(turn,p['delta_deg'])
    real=np.r_[[s['rms'] for s in p['parts']],turn]
    close(real,[k['repaired'] for k in p['allocation']])
    close(np.linalg.norm(real/np.array([.01]*3+[.2]*2)),p['r'])
    assert p['r']<=p['delta']==T['delta'] and all(x['peak']<=P['peak_mm'] for x in p['parts'])
    assert b[2]['geometry']['ok'] and b[2]['geometry']['lead']
    g2,g8=[rec(label)['measure'] for label in h0['endpoints']]
    rad=(np.array(g8['rad_gradient'])-g2['rad_gradient'])/6
    close(rad,p['rad_gradient'])
    close(rad*np.radians(turn),p['terms_mm'][3:])
    close(sum(p['terms_mm']),p['P'])
    close([row['predicted'] for row in p['allocation']],p['terms_mm'])
    close(abs(sum(p['terms_mm'][:3])-p['table_mm']),p['e_map'])
    scores=[audit(k)['S6']/6 for k in h0['measured_scores']]
    assert len(scores)>=2
    close(np.ptp(scores),p['e_repeat'])
    close(max(.003,5*np.ptp(scores),2*p['e_map']),p['eps'])
    assert p['validate']==(p['P']>p['eps'])
    if local:
        z2,z8=[load(LOC/'adjoint'/(k+'.npz'))['table'] for k in h0['endpoints']]
        z=(z8-z2)/6
        assert sha(z)==h0['table_gradient_sha']
        grad=load(LOC/'gradient/B1.npz')
        assert [sha(f) for f in grad['fields']]==h0['field_sha']
        shape=[np.vdot(g,w-v) for g,w,v in zip(grad['fields'],b[1],a[1])]
        close(shape,p['terms_mm'][:3],1e-8)
        close(np.vdot(z,mesh('B2')['tb'][:,:9]-mesh('B1')['tb'][:,:9]),p['table_mm'],1e-8)
        from surface import sizes
        stats=sizes(a[1],b[1])[1]
        close([k['rms'] for k in stats],real[:3])
    if result_path('B2').exists():
        d=read(result_path('B2'))
        assert d['prediction_sha']==filehash(pred_path('B2')) and rec(d['validation'])['epoch']>p['sealed_epoch']
        v=audit(d['validation'])
        A=(v['S6']-audit(p['baseline'])['S6'])/6
        close(A,d['A']);close(A/p['P'],d['rho'])
        assert d['accepted']==bool(v['ok'] and not d['regressions'] and A>p['eps'] and d['rho']>=.1)
        if d['reason']=='reversal':assert A< -p['eps'] and d['next_delta'] is None
        elif not d['accepted'] or d['rho']<.4:close(d['next_delta'],.5)
        elif d['rho']>.75 and p['r']>=.8 and not d['risk_flags'] and not p['warnings']:close(d['next_delta'],1.5)
        else:close(d['next_delta'],1)
        if (OUT/'control.json').exists():
            ctl=read(OUT/'control.json')
            seq=[audit(i)['D6'] for i in ctl['labels']]
            close(np.diff(seq),[ctl['shape'],ctl['angle_at_new_shape']])
            assert d['accepted'] and restore('B2s')[2]['hashes']==b[2]['hashes'] and restore('B2s')[0]['angles']==a[0]['angles']

def verify(local=False):
    assert __debug__
    b=ledger();rows=b['items'];assert len(rows)<=18 and len({r['label'] for r in rows})==len(rows)
    key=restore('B1')[2]['key'];assert key.startswith('fab22e7e') and filehash(lattice('B1'))==read(OUT/'static/B1.json')['mesh']
    old=load(ROOT.parent/'MAG-017B/study/evidence/B1v.npz')['data']
    x=old[80::40,2]*1000/old[80::40,1]
    close([x[-1]-x[0],x[1]-x[0],(x[-1]-x[-3])/2],[15.913771,-.663530,3.166253],5.e-7)
    assert read(OUT/'dry_test.json')['restart_denied'] and test()['solver_starts']==0
    peak=0
    for i,v in enumerate(rows):
        k=v['label'];r=rec(k)
        assert v['code']==r['code'] and v['epoch']==r['batch_epoch'] and v['state']==r['state']
        assert 0<=v['epoch']-b['epoch']<28800
        overlap_items=[u for u in rows[:i+1] if u.get('exit',float('inf'))>v['epoch']]
        peak=max(peak,len(overlap_items))
        assert peak<=4 and sum(u['np'] for u in overlap_items)<=8
        if v['state']=='reserved':continue
        assert v['exit']==r['finished_epoch']
        close(r['e2e_s'],v['exit']-r['epoch'])
        if local:
            assert filehash(WORK/k/'Robot17.java')==v['code']
            if r.get('log_hash'):assert filehash(WORK/k/'batch.log')==r['log_hash']
        if not valid(r):continue
        assert r['state']=='solved' and r['trace']['uniform'] and r['trace']['cores']==[r['np']]
        assert len(r['trace']['retimed'])==0 and r['trace']['accepted']==int(round(r['end']*1000))*(2 if r['mode']=='adjoint' else 1)
        assert r['e2e_s']>=r['wall_s']>=r['solve_s']>0 and r['cpu_avg']>0
        assert r['key']==restore(r['name'])[2]['key'] and r['table']==read(OUT/'imports'/(r['name']+'.json'))['table']
        if local:assert digest(summary(raw(k)))==digest(r['trace'])
        score(k)
        if r['mode']=='adjoint':
            a=r['measure'];angles=np.array(a['rad_gradient'])
            assert np.max(abs(angles))<1.e-8 if r['end']==.24 else np.linalg.norm(angles)>1.e-10
            np.testing.assert_allclose(angles,a['fd_stress_gradient'],rtol=1.e-6,atol=1.e-8)
            if local:assert a['adjoint_sha']==sha(load(LOC/'adjoint'/(k+'.npz'))['table'])
    if rows:assert b['epoch']==rows[0]['epoch']
    for g in batches():
        rs=[rec(l) for l in g['labels']]
        close(timing(rs)[2],g['elapsed']);close(g['rate'],g['valid']*3600/g['elapsed'])
        if g['ok']:
            assert all(valid(r) for r in rs) and overlap(rs)['ok']
    for branch,s in gates.state().items():
        assert s['used']<=1
        if s['status']=='STOPPED':
            try:gates.guard(branch)
            except Halt:pass
            else:raise AssertionError('restart leak')
    if pred_path('B2').exists() and not stopped('OPT'):proposal_check(pred('B2'),local)
    if (OUT/'end.json').exists():
        end=read(OUT/'end.json')
        assert end['starts']==len(rows) and not any(q['state']=='reserved' for q in rows)
    log('verified',len(rows),'starts',peak,'peak',len(batches()),'batches')
if __name__=='__main__':verify('--local' in sys.argv)
