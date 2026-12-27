"""Offline transpose and volume checks, no COMSOL dynamics or trial selection."""
from shape import *
def run():
    d,a,r=restore('S00')
    src=ROOT.parent/'MAG-015'/'study'
    old=read(src/'imports/S00.json')
    if not (OUT/'imports/S00.json').exists():build('S00',True)
    g=mesh('S00')
    assert old['table']==sha(g['tb']) and filehash(FIXED)==old['mesh']
    check=inspect(d,a);assert check['ok']
    rng=np.random.default_rng(16001)
    z=rng.standard_normal((len(g['tb']),9))
    u=pullback(z)
    rows=[];slope=[];vec=[]
    for k,f in enumerate(a):
        c=Chart(k,f,u[k])
        q=(nd.gaussian_filter(rng.standard_normal(SH),2.25)*c.lift)
        q/=abs(q).max()
        dv=(volume(f+1e-5*q)-volume(f-1e-5*q))/2.e-5
        vol=inner(q,c.vol)
        assert abs(vol-dv)<.002
        tangent=q-c.lift*(vol/c.den)
        vec.append(tangent);slope.append(inner(c.g,q))
        rows.append(dict(k=k,volume_differential=vol,volume_check=dv,pullback=slope[-1],
                         active=c.info['active'],old_dot=c.info['old_projection_after']))
    for k in range(3):
        t=np.zeros_like(a);t[k]=vec[k]
        eps=2e-5
        e=build('S00',probe=a+eps*t);b=build('S00',probe=a-eps*t)
        direct=inner(z,(e-b)[:,:9])/(2*eps)
        rows[k].update(mapping_check=direct,error=abs(direct-slope[k]))
        assert abs(direct-slope[k])<1e-5*max(1,abs(slope[k]))
    payload=dict(seed=16001,source=r['key'],S00_files={ext:filehash(src/'design'/('S00.'+ext)) for ext in ['json','npz']},
                 lattice=old['mesh'],S00_table=old['table'],checks=rows,geometry=check)
    put(OUT/'preflight.json',payload)
    print(rows)
if __name__=='__main__':run()
