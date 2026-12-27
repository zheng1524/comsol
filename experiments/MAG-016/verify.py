"""No COMSOL required. Validate lineage, actual shape steps, terminal gradients, dynamics and predicted signs."""
from evidence import *
def verify(deep=True):
    b=ledger()
    assert P['base']=='99b180f5b07ee9a45f12646557166ab4a54d5d62'
    d,a,start=restore('S00')
    assert read(OUT/'preflight.json')['source']==start['key']
    assert read(OUT/'preflight.json')['S00_table']==sha(mesh('S00')['tb'])
    diag=read(OUT/'diagnostics/d09.json')
    assert abs(diag['scalar_field']-diag['scalar_native'])<1.e-10 and diag['contact_norm']>0
    assert read(OUT/'diagnostics/d07.json')['relative']<1e-9 and audit('d09')['ok']
    spans=[]
    for e in b['items']:
        label=e['label'];r=rec(label)
        if deep:source(label)
        assert e['code']==r['code'] and e['state']==r['state']
        spans.extend([(e['epoch'],1),(e['epoch']+e.get('seconds',1.e6),-1)])
        if 'seconds' in e:assert e['epoch']+e['seconds']<b['epoch']+b['limit']+45
        if (AUD/(label+'.json')).exists():
            q=audit(label);t=track(label)
            assert r['state']=='solved' and r['code']==q['code']
            if r['end']==.96:
                data=t['data'];cm=data[:,2]*1e3/data[:,1]
                assert abs(((cm[320]-cm[160])/4)-q['values'][0])<1e-10
                if deep:
                    g=mesh(r['name'])
                    np.testing.assert_allclose(determinant(g,t['nm']*1e-6)[:,:4],t['J'][:,:4],atol=1.e-7)
            assert abs(t['ratio'].max()-q['peak_support'])<1e-8
    assert np.cumsum([s for _,s in sorted(spans)]).max()<=2
    p=OUT/'prediction.json'
    if p.exists():
        proof=read(p)
        assert filehash(p)==(OUT/'prediction.sha256.md').read_text().split()[0]
        assert proof['protocol']==filehash(ROOT/'protocol.json')
        for entry in b['items']:
            if entry['name']!='S00':assert entry['epoch']>proof['epoch']
        g=load(OUT/'gradient.npz')['g']
        assert sha(g)==proof['gradient']
        z,dx,hist=extract()
        if deep:
            for tag in ['T4','T8']:
                u=load(OUT/'adjoint'/(tag+'_fsens.npz'))['fsens'].T.reshape(-1,8,9)
                from gauss import ids_xyz
                ix=ids_xyz(mesh('S00'))[0]
                np.testing.assert_allclose((N@N.T)@u,load(OUT/'adjoint'/(tag+'.npz'))['table'][ix],rtol=1e-12,atol=1e-12)
            charts=gradients(z)
            for grad,c in zip(g,charts):np.testing.assert_allclose(grad,c.g,rtol=1e-8,atol=1e-10)
        for pair in proof['pairs']:
            states=[]
            for row in pair['arms']:
                name=row['name'];q,u,v=restore(name)
                assert q==d and v['key']==row['key'] and v['geometry']['ok'] and v['parent']==start['key']
                assert filehash(OUT/'design'/(name+'.npz'))==row['design_hash']
                assert sha(mesh(name)['tb'])==row['table']
                for k in range(3):
                    if k not in pair['indices']:assert np.array_equal(u[k],a[k])
                    assert abs(volume(u[k])-volume(a[k]))<3e-6
                    if deep and k in pair['indices']:
                        np.testing.assert_allclose(charts[k].repair(pair['scale']*row['sign'])[0],u[k],rtol=0,atol=1e-9)
                if deep:assert inspect(q,u)['ok']
                states.append((u,mesh(name)['tb'][:,:9]))
            plus,minus=states
            assert abs(inner(g,plus[0]-minus[0])-pair['delta_pred'])<1e-9*max(1,abs(pair['delta_pred']))
            assert abs(inner(z,plus[1]-minus[1])-pair['delta_table'])<1e-9*max(1,abs(pair['delta_table']))
            print('audit',compare(pair,hist))
    print('OK',len(b['items']),'entries',len(list(AUD.glob('*.json'))),'motion records')
if __name__=='__main__':verify('--quick' not in sys.argv)
