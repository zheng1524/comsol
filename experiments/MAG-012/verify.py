"""No simulations or publication. Verify provenance, closure, total mass, derivatives, media and counts."""
from analyze import *
from PIL import Image,ImageSequence
from collections import Counter
def check(full=False):
    b=ledger()
    assert b['F']<=30 and b['R']<=6 and b['P']<=768
    assert all(q['state']!='reserved' for q in b['items'])
    for k in ['P','R','F','test2']:
        np.testing.assert_allclose(sum(q['charged'] for q in b['items'] if q['kind']==k),b[k])
    p=read(OUT/'progress.json')
    assert digest(read(B/'diagnostic.json'))==p['plan_hash'] and digest(S)==p['config_hash']
    assert read(OUT/'pilot.json')['model']==physics and read(OUT/'pilot.json')['ok']
    assert read(OUT/'plane_check.json')['model']==fingerprint('common geometry solid material mechanics plane')
    ids=p['completed'];assert len(set(ids))==len(ids)==(120 if full else 100)
    sols={a['id']:a for a in [get(i) for i in ids]}
    for s in S['seeds']:
        rg=np.random.default_rng(s)
        for j in range(32):
            a=sols[ident(s,j)]
            assert digest(a['z'])==digest(birth(rg))
        assert len([a for a in sols.values() if a['seed']==s])==40 or not full
    assert set(ids)=={a['id'] for a in read_table('candidates')}
    assert archive(list(sols.values()),freeze())==(p['archive'],p['decisions'])
    for a in sols.values():
        if a['parent']:assert a['root']==sols[a['parent']]['root']
        assert a['model']==model
        if not a['geometry']['ok']:assert 'runs' not in a;continue
        geo=a['geometry']
        assert len(geo['cores']) in [1,2,3] and min(geo['cores'])>=350 and abs(sum(geo['cores'])-2800)<=14
        assert abs(geo['gel']-10400)<=52 and geo['min_gap']>=1.045
        assert a['eligible']==all(t['usable'] for t in a['runs'].values())
        if a['J'] is not None:assert a['J']==min(t['D'] for t in a['runs'].values())
    assert b['P']==2*sum(a['geometry']['ok'] for a in sols.values())+sum(x['kind']=='P' and x['state']=='interrupted' for x in b['items'])
    quarters=read_table('quarters');n=0;worst_cm=0.;short=0
    for tag,t,g,tilt,row in runs():
        z=trajectory(t);n+=1
        assert len(z['x'])==len(z['pressure'])==len(z['cm'])==row['frames']
        assert np.isfinite(z['x']).all() and np.min(z['pressure'])>=0
        if len(z['n'])==3:
            pose=z['R'][:,:,0]
            assert row['key']==digest([physics,designs(tag),g,tilt])
        else:pose=z['R'][:,:,:2]
        pts=np.concatenate([z['x'],pose],1)
        w=np.r_[z['mass'],z['mb']]
        err=abs(z['cm']-np.einsum('n,tni->ti',w/w.sum(),pts)).max()
        assert err<.00051;worst_cm=max(worst_cm,err)
        r=[a for a in quarters if a['tag']==t]
        if row['D'] is None:
            assert not r and not row['numeric'];short+=1
            continue
        assert len(z['x'])==321 and len(r)==4
        x=z['cm'][160:,0]
        np.testing.assert_allclose((x[-1]-x[0])/4,row['D'],atol=1e-10)
        for a,h in zip(r,decompose(x,40)['cycles']):
            for k,v in h.items():np.testing.assert_allclose(float(a[k]),v,atol=1e-9)
            if a.get('C_mm'):
                np.testing.assert_allclose(sum(float(a[k+'_mm']) for k in 'CSE'),h['J_mm'],atol=1e-9)
    for t in read(OUT/'qualified.json')['accepted']:
        assert approved(t)
        assert read(OUT/'plans'/(t+'_fd.json'))['ok']
        for resp in read(OUT/'plans'/(t+'_accept.json')):
            plan=read(OUT/'plans'/(resp['tag']+'.json'))
            np.testing.assert_allclose(sum(plan['components'].values()),resp['predicted'],atol=1e-10)
            y=[result3(resp['tag'],g) for g in 'HL']
            assert resp['accepted']==(all(a['usable'] for a in y) and resp['actual']>1e-8)
            np.testing.assert_allclose(min(resp['D'])-result3(t,plan['ground'])['D'],resp['actual'])
    if full:
        assert all((OUT/'solid'/(label('3163_019',g,a)+'.json')).exists() for g in 'HL' for a in [-2,2])
        assert len(read_table('tilt'))==6
    media={}
    for path in (ROOT/'figures').iterdir():
        with Image.open(path) as im:
            for frame in ImageSequence.Iterator(im):frame.load()
            media[path.name]=im.n_frames
    assert media['nominal.gif']>60 and media['overview.png']==1 and media['changes.png']==1
    out=dict(proposals=len(ids),motions=n,incomplete=short,closed_cycles=len(quarters),max_quantized_cm_difference_mm=worst_cm,
             media=media,passed=True,stage='final' if full else 'front')
    log('verified',out)
    return out
if __name__=='__main__':
    final=len(read(OUT/'progress.json')['completed'])==120
    check(final)
