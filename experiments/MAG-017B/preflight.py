"""Input and static derivative checks. Never launches a dynamics job."""
from shape import *
import subprocess
def init(tag):
    seed=read(OUT/'seeds.json')[tag]
    name=seed['id'];d=seed['pose']
    path=ROOT.parent/'MAG-017A'/'preserved'/'inputs'/(seed['row']['id']+'.npz')
    a=load(path)['a']
    geo=inspect(d,a)
    assert geo['ok'] and geo['lead'] and geo['cover_min_field']>=-1.e-6
    assert [sha(f) for f in a]==seed['hashes']
    np.testing.assert_allclose(geo['cores'],seed['geometry']['cores'],rtol=0,atol=1.e-5)
    if not (OUT/'design'/(name+'.json')).exists():
        save(name,d,a,geo,run_id=seed['row']['run_id'],input_id=seed['initial_id'],seed=tag)
    assert restore(name)[2]['key']==seed['key']
    m=build(name,True);g=mesh(name)
    v=np.deg2rad(d['angles']);M=g['M']
    diff=np.zeros((2,2));eps=1.e-5
    def value(t):return 105000*np.column_stack((np.cos(t),np.sin(t)))
    np.testing.assert_allclose(M,value(v),rtol=1.e-13)
    diff=(value(v+eps)-value(v-eps))/(2*eps)
    np.testing.assert_allclose(diff,np.c_[-M[:,1],M[:,0]],rtol=2.e-9,atol=1.e-5)
    assert np.allclose(np.rad2deg(np.arctan2(M[:,1],M[:,0])),d['angles'],rtol=0,atol=1.e-10)
    result=dict(run_id=seed['row']['run_id'],key=seed['key'],input_id=seed['initial_id'],angles=d['angles'],M=M,
        volume=m['phases'],goal=geo['cores'],mesh=m['mesh'],mask=m['stable'],table=m['table'],axis=m['axis'],gap=geo['min_gap'],
        angle_fd_per_rad=diff,angle_max_error=abs(diff-np.c_[-M[:,1],M[:,0]]).max())
    put(OUT/'static'/(tag+'.json'),result)
    return result
def check(tag):
    name=tag+'0';d,a,r=restore(name)
    rng=np.random.default_rng(17020+ord(tag));g=mesh(name)
    z=rng.standard_normal((len(g['tb']),9))
    u=pullback(name,z)
    checks=[]
    for k,f in enumerate(a):
        c=Chart(k,f,u[k]);q=nd.gaussian_filter(rng.standard_normal(SH),2.25)*c.lift
        q/=abs(q).max()
        dv=(volume(f+1e-5*q)-volume(f-1e-5*q))/2.e-5
        vol=inner(q,c.vol)
        t=np.zeros_like(a);t[k]=q-c.lift*(vol/c.den)
        eps=2.e-5
        e=build(name,probe=a+eps*t);b=build(name,probe=a-eps*t)
        direct=inner(z,(e-b)[:,:9])/(2*eps)
        slope=inner(c.g,q)
        checks.append(dict(part=k,volume_derivative=vol,volume_fd=dv,pullback=slope,
            mapping_fd=direct,error=abs(direct-slope),active=c.info['active']))
        log(name,checks[-1])
        assert abs(direct-slope)<1e-5*max(1,abs(slope))
        # Exact lattice-aligned planar cuts have a one-sided topology change.
        assert abs(vol-dv)<max(.003,.001*abs(dv))
    put(OUT/'static'/(tag+'_transpose.json'),checks)
if __name__=='__main__':
    if len(sys.argv)==1:
        subprocess.run([sys.executable,'-B',str(ROOT/'read_seeds.py')],check=True)
        table('inputs',[init(tag) for tag in 'BNRCD'])
    for tag in (sys.argv[1:] or 'BNR'):check(tag)
