"""Recompute the published score, phase splits, order and five-term accounting."""
from progress import *
def check(require_local=False):
    verify_inputs()
    b=ledger();jobs=b['items']
    for q in jobs:
        if q['state']=='reserved':continue
        label=q['label'];r=rec(label)
        assert r['state']==q['state'] and r['code']==q['code']
        assert r['key']==restore(r['name'])[2]['key']
        if r['state']!='solved':continue
        if require_local:
            assert filehash(WORK/label/'batch.log')==r['log_hash']
            assert filehash(WORK/label/'Robot17.java')==q['code']
        if r['mode']=='adjoint':
            a=r['measure']
            np.testing.assert_allclose(a['rad_gradient'],a['fd_stress_gradient'],rtol=1.e-6,atol=1.e-8)
            assert r['trace']['backward_last'][1]==0 and a['field_on_ms'][1]>=480
            if require_local:assert sha(load(LOC/'adjoint'/(label+'.npz'))['table'])==a['adjoint_sha']
        if not (AUD/(label+'.json')).exists():continue
        a=audit(label);v=load(OUT/'evidence'/(label+'.npz'))
        t=v['data'];np.testing.assert_allclose(v['cm'],t[:,2:5]*1.e3/t[:,1,None],atol=1.e-9)
        np.testing.assert_allclose(v['ratio'],t[:,7]/(9.81*t[:,1]))
        np.testing.assert_allclose(r['M_A_m'],mesh(r['name'])['M'],rtol=1e-9,atol=1.e-4)
        if len(t)==321:
            x=v['cm'][:,0]
            np.testing.assert_allclose((x[-1]-x[160])/4,a['signal_D_mm'],atol=1.e-10)
            np.testing.assert_allclose(np.diff(x[160::10]).reshape(4,4),a['quarters_mm'],atol=1.e-10)
            np.testing.assert_allclose(np.diff(x[160::40]),a['cycles'],atol=1.e-10)
            np.testing.assert_allclose(np.diff(x[160::10]).reshape(4,4).mean(0),a['phases'])
            assert a['ok']==all(a['tests'].values())
            assert a['tests']['net']==all(np.array(a['cycles'])>0)
            if a['ok']:
                assert .8<a['mean_support']<1.2 and .8<a['balanced_support']<1.2
                assert a['roll_deg']<=12 and a['peak_side']<=2 and not a['persistent']
                off=v['ratio'][160:-1]<=1.e-8
                assert not (off[1:]&off[:-1]).any()
    for tag in 'BNR':
        parent,scale,seq=route(tag)
        assert len(seq)<=4
        for d in seq:
            name=d['name'];p=pred(name);k=p['parent']
            assert p['gradient_sha']==filehash(HIST/(k+'.json'))
            h=read(HIST/(k+'.json'))
            assert p['parent_key']==restore(k)[2]['key'] and p['key']==restore(name)[2]['key']
            assert p['patch_sha']==filehash(OUT/'patches'/(name+'.npz'))
            expected=(np.array(rec(h['endpoints'][1])['measure']['rad_gradient'])-rec(h['endpoints'][0])['measure']['rad_gradient'])/4
            np.testing.assert_allclose(expected,p['rad_gradient'])
            np.testing.assert_allclose(expected*np.deg2rad(p['delta_deg']),p['terms_mm'][3:])
            np.testing.assert_allclose(sum(p['terms_mm']),p['predicted_mm'])
            np.testing.assert_allclose(p['D_parent'],audit(p['baseline'])['signal_D_mm'])
            assert p['saved']<=rec(d['validation'])['start']
            assert max(abs(np.array(p['delta_deg'])))<=2.000001
            if require_local:
                fields=load(LOC/'gradient'/(k+'.npz'))['fields']
                assert [sha(f) for f in fields]==h['field_sha']
                diff=restore(name)[1]-restore(k)[1]
                np.testing.assert_allclose([inner(v,u) for v,u in zip(fields,diff)],p['terms_mm'][:3],atol=1e-10)
            if not d['numerical']:
                v=audit(d['validation'])
                np.testing.assert_allclose(d['D_trial'],v['signal_D_mm'])
                np.testing.assert_allclose(d['D_trial']-d['D_parent'],d['raw_difference'])
            if d['accepted']:
                assert not d['numerical'] and audit(d['validation'])['ok']
                assert d['recovery'] or d['raw_difference']>p['resolution_mm']
                assert d['next_parent']==name
            else:assert d['next_parent']==p['parent']
        log('verified route',tag,len(seq),parent)
    for path in (OUT/'diagnostic').glob('*_grid.json'):
        diag=read(path);lab=diag['label']
        r=rec(lab);v=load(OUT/'evidence'/(lab+'.npz'))
        assert diag['excluded'] and diag['forward_reduced'] and r['trace']['backward_last'][1]==0
        assert not (AUD/(lab+'.json')).exists()
        np.testing.assert_allclose(v['J'][:,0].min(),diag['min_J'])
        np.testing.assert_allclose(v['J'][:,2].min(),diag['min_dense_J'])
        np.testing.assert_allclose(np.diff(v['cm'][120::10,0]),diag['transient_3T_4T'])
        np.testing.assert_allclose(diag['terminal_gradient_per_rad'],diag['stress_probe'],rtol=1e-6,atol=1e-8)
    if (OUT/'shape_only.json').exists():
        a=read(OUT/'shape_only.json')
        np.testing.assert_allclose(a['shape_change']+a['angle_on_new_shape'],a['joint_change'])
        np.testing.assert_array_equal(mesh(a['control'])['tb'],mesh(a['joint'])['tb'])
        np.testing.assert_array_equal(mesh(a['control'])['M'],mesh(a['parent'])['M'])
    log('verified',len(jobs),'reservations',sum(j['state']=='solved' for j in jobs),'solved',sum(j['state']=='reserved' for j in jobs),'active')
if __name__=='__main__':check('--local' in sys.argv)
