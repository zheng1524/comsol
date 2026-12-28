from shape import *
def check(tag):
    name=tag+'1';d,a,r=restore(name)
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
