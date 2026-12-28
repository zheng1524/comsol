"""Map a COMSOL fsens field (interpolated at 8 points) to partials w.r.t. 8 octant inputs."""
from mapping import *

def ids_xyz(g):
    co=np.einsum('qi,eik->eqk',N,g['x'][g['e']])
    ids=np.ravel_multi_index(np.floor(2*(co-LO-offset)/h).astype(int).transpose(2,0,1),2*NGRID)
    np.testing.assert_array_equal(g['gauss'],g['tb'][ids])
    return ids,co

def direct(g,nm):
    ids,co=ids_xyz(g)
    x=co[:,:,0]+np.einsum('qi,ei->eq',N,nm[g['e'],0])*1e-6
    mass=(g['gauss'][:,:,:5]@g['rho'])*h.prod()/8
    out=np.zeros((len(g['tb']),9))
    cm=(mass*x).sum()/mass.sum()
    out[ids,:5]=(x-cm)[:,:,None]*g['rho']*h.prod()/8/mass.sum()
    return cm,out

def unpack(g,lines):
    a=np.stack([np.fromstring(v[8:],sep=' ') for v in lines if v.startswith('M17 MAT ')])
    ids,co=ids_xyz(g)
    assert len(a) in [9,18] and a.shape[1]==ids.size+2
    a=a[a[:,1]==a[:,1].max()]
    np.testing.assert_array_equal(a[:,0],np.arange(9))
    f=a[:,2:].T.reshape(*ids.shape,9)
    assert np.isfinite(f).all()
    # Calibrated shdisc(1): inverse Gram action from a direct tensor-product marker test.
    y=(N@N.T)@f
    z=np.zeros((len(g['tb']),9));z[ids]=y
    return z
