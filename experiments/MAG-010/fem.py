"""Fitted independent 3-D hexahedra for COMSOL, in the 009 design coordinates."""
from lab import *
from mapping import mmc
from boundary import eval_rbf,magnets,materials
from itertools import product

def build(tag):
    name=tag.split('_')[0]
    q=params(tag)
    g=SEEDS[name]
    a=rows(g)
    xs,b,t,w=a.T
    c,Q,_=bay(g,q['pose'])
    off=.20+1.05-b.min()
    o=centers(g)[0]
    # Label by reference stations. Exactly match the six rigid faces and two
    # local aperture walls. Near the package the grid rotates with its frame.
    x0,x1=xs[6:8]
    endpoints=np.stack([np.array(g['cores'][i])[:2,0]+q[k][:2] for i,k in enumerate(('plus','minus'))])
    cuts=list(xs)+[x0+3,x0+6,x0+9,x0+12,x0+15]+list(endpoints.ravel())
    xx=np.unique(cuts)
    assert np.diff(xx).min()>.15
    grid=np.zeros((len(xx),5,7,3))
    for i,x in enumerate(xx):
        box=x0<=x<=x1
        k=int(x<x0)
        if box:
            y0,hy,z0,hz=c[1],3.25,c[2],6.5
        else:
            left,right=endpoints[k]
            s=np.array([np.clip((x-left)/(right-left),0,1)])
            y0,z0,hy,hz=mmc(g,k,q[('plus','minus')[k]],s)[2][0]
        for j,l in product(range(5),range(7)):
            dy=(j-2)*hy
            dz=(np.array([-8,-6.5,-4,0,4,6.5,8]) if box else hz*np.array([-1.4,-1,-.55,0,.55,1,1.4]))[l]
            p=np.array([x,y0+dy,z0+dz])
            for _ in range(16):
                r=eval_rbf(p[None],o,q['body'])[0]
                if box:
                    local=Q.T@(p-c)
                    p=c+Q@np.array([x-x0-9,dy if 0<j<4 else local[1],dz if 0<l<6 else local[2]])
                elif i==0:p[0]=-r
                elif i==len(xx)-1:p[0]=x+r
                if j==0:p[1]=np.interp(p[0],xs,b)-r
                if j==4:p[1]=np.interp(p[0],xs,t)+r
                if l in (0,6):p[2]=np.sign(l-3)*(.5*np.interp(p[0],xs,w)+r)
            grid[i,j,l]=p
    grid[:,:,:,1]+=off
    iv=np.arange(grid.size//3).reshape(grid.shape[:3])
    el=[];ids=[];foot=[]
    for i,j,l in product(range(len(xx)-1),range(4),range(6)):
        mid=(xx[i]+xx[i+1])/2
        if j==0 and l in (2,3) and x0+6<mid<x0+12:continue
        material=1
        if 1<=j<=2 and 1<=l<=4:
            if x0<mid<x1:material=4
            for k,(left,right) in enumerate(endpoints):
                if left<mid<right:material=2+k
        # COMSOL tensor product order: x is fastest.
        cell=[iv[i+u,j+v,l+s] for s,v,u in product([0,1],repeat=3)]
        el.append(cell);ids.append(material)
        if j==0:foot.append(np.array(cell)[[0,1,4,5]])
    nodes=grid.reshape(-1,3)
    el=np.array(el)
    ids=np.array(ids)
    foot=np.array(foot)
    used=np.unique(el)
    nodes=nodes[used]
    el=np.searchsorted(used,el)
    foot=np.searchsorted(used,foot)
    # 2x2x2 Gauss checks volume, centroid, moments and orientation.
    xyz=nodes[el]
    idx=np.array([[i,j,k] for k,j,i in product([-1,1],repeat=3)])
    vol=np.zeros(4);mom=np.zeros(3);inertia=np.zeros((3,3))
    second=np.zeros((3,3))
    rho=np.array([1.05,2.5,2.5,1302/1521])
    jmin=np.inf
    for h in idx/np.sqrt(3.):
        co=1+idx*h
        N=co.prod(1)/8
        dN=(N[:,None]/co)*idx
        jac=np.linalg.det(xyz.transpose(0,2,1)@dN)
        jmin=min(jmin,jac.min())
        assert jmin>0
        vol+=np.bincount(ids-1,jac,minlength=4)
        pos=N@xyz
        mom+=(jac*rho[ids-1])@pos
        second+=(pos.T*(jac*rho[ids-1]))@pos
        rr=(pos-(c+[0,off,0]))@Q
        inertia+=rho[-1]*np.einsum('i,ijk->jk',jac*(ids==4),
                      np.sum(rr*rr,1)[:,None,None]*np.eye(3)-rr[:,:,None]*rr[:,None,:])
    assert abs(vol[-1]-1521)<.0001
    expected=1302*((DIMS@DIMS)-DIMS**2)/12
    np.testing.assert_allclose(inertia,np.diag(expected),atol=2e-5)
    second-=np.outer(mom,mom)/(rho@vol)
    info=dict(seed=name,offset=off,vertices=len(nodes),elements=len(el),bottom_faces=len(foot),
              min_jac_mm3=jmin,volume=vol,design_volume=np.r_[materials(name,q,.24)[0]-magnets(g,q).sum(),magnets(g,q),1521],
              mass_mg=rho@vol,centroid_mm=mom/(rho@vol),bay_inertia_mg_mm2=inertia,
              full_inertia_mg_mm2=np.trace(second)*np.eye(3)-second,
              initial_ground_min=nodes[foot,1].min(),tau_at_30mT_uNm=vol[1:3]*61.9*.03*[1,-1],
              signed_moment_Am2=vol[1:3]*61.9e-6*[1,-1],history=read(path(tag))['volume_mm3'])
    return nodes,el,ids,foot,info

if __name__=='__main__':
    for tag in ('U0_0','U0_3'):
        *_,report=build(tag)
        print(tag,report)
        put(OUT/'fem'/(tag+'_mesh.json'),report)
