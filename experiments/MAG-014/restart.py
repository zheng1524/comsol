"""Export actionable cases, independently verify a static rebuild from the saved arrays."""
from controls import *
NEXT=ROOT/'next_start'
def chosen():
    out={}
    for n in ('B1','B2'):
        p=TEST/(n+'_decision.json')
        if p.exists() and (tag:=read(p).get('selected')):
            out[tag]='risk_step'
    for tag in ['D_M2','D_M3','D_M0','D_perp']:
        p=TEST/(tag+'.json')
        if p.exists() and read(p)['accepted']:out[tag]='combination' if tag=='D_M2' else 'body_control'
    return out
def export():
    selected=chosen()
    for t,role in selected.items():
        z,f=fields(t);r=result(t);p=read(path(t));y=read(TEST/(t+'.json'))
        assert r['ok'] and y['accepted'] and y['actual'][0]>.003
        dest=NEXT/t
        m=read(OLD/'next_start'/A/'manifest.json')
        assert all(z[k]==v for k,v in m['rigid'].items())
        m.pop('settings_hash',None)
        m.update(id=t,parent=p['parent'],hashes=hashes(f),configuration=digest(S),physics=physics,geometry=p['geometry'],baseline=r['outputs'],
                 role=role,verified_eligible=True,base=PROTOCOL['base'],parent_hashes=read(path(p['parent']))['hashes'],plan=filehash(PLAN/(t+'.json')))
        if not (dest/'material.npz').exists():pack(dest/'material.npz',a=np.stack(f))
        m['file']=filehash(dest/'material.npz');m['settings_hash']=digest([m['rigid'],m['contact'],m['lattice'],S])
        put(dest/'manifest.json',m);put(dest/'physics.json',S)
    put(NEXT/'selection.json',dict(cases=selected,policy='Accepted projected B steps and eligible D tests. Raw B is comparison only. No state is warm-started.'))
def verify():
    rows={}
    for t,role in read(NEXT/'selection.json')['cases'].items():
        p=NEXT/t;m=read(p/'manifest.json');s=read(p/'physics.json');a=load(p/'material.npz')['a']
        assert m['file']==filehash(p/'material.npz') and m['configuration']==digest(s)==digest(S) and m['physics']==physics
        assert a.shape==(3,*SH) and a.dtype==np.float64 and hashes(a)==m['hashes']==read(path(t))['hashes']
        assert m['settings_hash']==digest([m['rigid'],m['contact'],m['lattice'],s])
        assert m['plan']==filehash(PLAN/(t+'.json')) and m['parent_hashes']==read(path(m['parent']))['hashes']
        assert read(TEST/(t+'.json'))['accepted'] and m['baseline']==result(t)['outputs']
        z=m['rigid'];check=inspect(a,z['Q']);assert check['ok']
        model=Grid(z,.52,list(a))
        q=trajectory(t)
        for v,w in [(model.x0,q['x0']),(model.R0,q['R'][0]),(model.mass,q['mass']),(model.idx if hasattr(model,'idx') else model.ids,q['ids'])]:
            np.testing.assert_array_equal(v,w)
        rows[t]=dict(mass=model.total,nodes=len(model.ids),angles=z['angles'][:2],verified=True,source=m['file'],role=role)
    put(NEXT/'verified.json',dict(cases=rows,method='New process. Rebuild grid, mass, rigid poses, initial node positions and hard geometry from the exported arrays. Zero time steps.'))
    print('restart checks',list(rows))
if __name__=='__main__':
    if sys.argv[1]=='check':verify()
    elif sys.argv[1]=='export':export()
    else:raise ValueError('use export or check')
