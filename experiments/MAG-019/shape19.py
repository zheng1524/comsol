"""Four bounded shape directions, preserving each core and shell volume independently."""
from engine19 import *
from scipy.optimize import brentq
from scipy.special import expit
@functools.lru_cache(None)
def basis(root):
    pose,a=seed(root)
    x,z,y=mp.X[:,None,None],mp.Y[None,:,None],-mp.Z[None,None,:]
    # Do not displace the lower surface near the entire PCB datum.
    pcb=pose['Q'][1][0]
    foot=np.clip((abs(x-pcb)-10)/5,0.,1.)*expit((4.5-z)/.70)
    rear=np.exp(-((x-21)/11)**2)
    front=np.exp(-((x-79)/11)**2)
    longitudinal=foot*(front-rear)
    diagonal=longitudinal*np.tanh(y/4.)
    # A protected, broad dorsal area absorbs tiny residual volume changes.
    dorsal=expit((z-10)/.6)*np.exp(-((x-50)/27.)**2)
    return longitudinal,diagonal,dorsal

def make(root,q):
    assert len(q)==4 and np.linalg.norm(q)<=1.001
    pose,a=seed(root);b=a.copy()
    u,v,cap=basis(root)
    # q0 and q2 shape the support patches; q1 and q3 displace the cores in height and width.
    dz=.19*q[1];dy=.18*q[3]
    b[0]=a[0]+.34*(q[0]*u+q[2]*v)
    v0=mp.volume(a[0])
    offset=brentq(lambda c:mp.volume(b[0]+c*cap)-v0,-.7,.7,xtol=1.e-10)
    b[0]+=cap*offset
    for k,s in [(1,1),(2,-1)]:
        if abs(dz)+abs(dy)<1e-10:continue
        # Solver axes X, vertical, right. +dy moves the core to the left.
        b[k]=mp.interp(a[k],mp.XYZ-[0.,s*dz,-dy]).reshape(mp.SH)
        b[k]=mp.level([b[k]],mp.volume(a[k]))[0][0]
    v=mp.inspect(pose,b)
    assert v['ok'],v.get('reason')
    assert np.max(np.abs([mp.volume(f)-mp.volume(g) for f,g in zip(a,b)]))<1.e-4
    return b,v
def test_shape(root,q,levels=('L','H')):
    a=seed(root)[1];b,geo=make(root,q)
    info=sh.movement(a,b)
    # A trial must fit both frozen lattices, including omitted soft tails.
    for level in levels:
        grid=mesh.L if level=='L' else mesh.H
        h=(mp.HI-mp.LO)/grid
        nodes=mp.grid([np.linspace(s,t,k+1) for s,t,k in zip(mp.LO,mp.HI,grid)])
        idx=mp.grid([np.arange(k) for k in grid])
        pts=nodes[np.ravel_multi_index(idx.T,grid+1),None]+mp.grid([(np.arange(k)+.5)/k for k in mp.S['quadrature']])[None]*h
        def occ(f):return expit(mp.rate*mp.interp(f,pts.reshape(-1,3))).reshape(pts.shape[:2]).mean(1)
        keep=occ(a[0])>4e-7
        alt=occ(b[0])
        assert alt[keep].min()>1.e-9 and alt[~keep].sum()*h.prod()<.01 and alt[~keep].max()<4e-6,'lattice'
    return dict(coefficients=q,hashes=list(map(hasharray,b)),gap=geo['min_gap'],
           rms_um=[v['rms']*1000 for v in info],peak_um=max(v['peak'] for v in info)*1000)
if __name__=='__main__':
    data=[]
    for n in ['B05','B03']:
        for q in (.36*np.array([[1,1,1,1],[1,-1,1,-1],[1,1,-1,-1],[1,-1,-1,1]])):
            for s in (1.,-1.):
                try:
                    j=test_shape(n,(s*q).tolist())
                    print(n,np.round(j['rms_um'],1),round(j['peak_um'],1),j['gap'],flush=True)
                    data.append(dict(root=n,**j))
                except Exception as exc:print('failed',n,q*s,repr(exc),flush=True)
    put(OUT/'geometry_preflight.json',data)
