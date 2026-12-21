"""Overlaid triangles on a common conforming mesh. mm, mg, s."""
import numpy as np
import shapely as sh
from geometry import C, LX, LY, LZ, AX, AZ

def envelope(g,div):
    """The case and local aperture align with element boundaries. Across
    their projections the remaining Z layers are still real gel."""
    x,y = g["bay"]
    a = np.vstack((g["arms"][0],g["arms"][2]))
    cut = x+(LX-AX)/2
    knots = np.sort(np.r_[a[:,0],cut,cut+AX])
    target = C["mesh"]["target_mm"]
    xx = np.concatenate([np.linspace(u,v,max(1,round((v-u)/target))*div,endpoint=False)
                         for u,v in zip(knots[:-1],knots[1:])]+[knots[-1:]])
    rows = C["mesh"]["rows"]*div
    pts,ww = [],[]
    for u in xx:
        b,t,w = [np.interp(u,a[:,0],k) for k in a.T[1:]]
        eta = np.linspace(b,t,rows+1)
        # Transition smoothly from the case faces to unconstrained sections.
        s = np.clip(1-max(x-u,u-x-LX,0)/4,0,1)
        levels = np.interp(np.arange(rows+1),[0,2*div,6*div,rows],[b,y,y+LY,t])
        yy = (1-s)*eta+s*levels
        if min(np.diff(yy))<=0:
            raise ValueError("mesh_layers")
        pts.extend(zip(np.full_like(yy,u),yy))
        ww.extend(np.full_like(yy,w))
    v = np.array(pts)
    ids = np.arange(len(v)).reshape(len(xx),-1)
    Q = np.stack((ids[:-1,:-1],ids[1:,:-1],ids[1:,1:],ids[:-1,1:]),-1).reshape(-1,4)
    ring = np.r_[ids[:-1,0],ids[-1,:-1],ids[:0:-1,-1],ids[0,:0:-1]]
    tied = np.flatnonzero((v[:,0]>=x-1e-9)&(v[:,0]<=x+LX+1e-9)&
                          (v[:,1]>=y-1e-9)&(v[:,1]<=y+LY+1e-9))
    u,r = v[Q].mean(1).T
    omit = (LZ*((u>x)&(u<x+LX)&(r>y)&(r<y+LY))+
            AZ*((u>cut)&(u<cut+AX)&(r<y)))
    assert not np.intersect1d(tied,ring).size
    rigid = np.r_[tied,np.arange(len(v),len(v)+4)]
    v = np.vstack((v,[[x,y],[x+LX,y],[x+LX,y+LY],[x,y+LY]]))
    v[:,1]-=g["floor"]
    return v,np.array(ww),Q,rigid,ring,omit

def grid(g, div):
    if g["coat"] is not None:
        return envelope(g,div)
    points, quads, ids = [], [], {}
    widths = []
    def node(x,y,w):
        key = round(x,10),round(y,10)
        if key not in ids:
            ids[key] = len(points)
            points.append([x,y])
            widths.append(w)
        return ids[key]
    h0 = len(g["arms"])==4
    for k,a in enumerate(g["arms"]):
        target = 1. if h0 else C["mesh"]["target_mm"]
        xx = np.concatenate([np.linspace(u,v,max(1,round((v-u)/target))*div,endpoint=False)
                             for u,v in zip(a[:-1,0],a[1:,0])] + [a[-1:,0]])
        col = None
        for x in xx:
            b,t,w = [np.interp(x,a[:,0],u) for u in a.T[1:]]
            if h0:
                neck = g["arms"][1 if k<2 else 2][0,1:3]
                levels = [0,*neck,5] if k in [0,3] else neck
                yy = np.concatenate([np.linspace(u,v,2*div,endpoint=False)
                                     for u,v in zip(levels,levels[1:])] + [[t]])
            else:
                yy = np.linspace(b,t,C["mesh"]["rows"]*div+1)
            new = [node(x,y,w) for y in yy]
            if col is not None:
                quads.extend(zip(col[:-1],new[:-1],new[1:],col[1:]))
            col = new
    x,y = g["bay"]
    v = np.array(points)
    bound = np.flatnonzero((np.abs(v[:,0]-x)<1e-9)|(np.abs(v[:,0]-x-LX)<1e-9))
    # Four rigid corners, in CCW order. All shared nodes and those corners
    # are constrained by one planar free rigid transform.
    corners = np.array([[x,y],[x+LX,y],[x+LX,y+LY],[x,y+LY]])
    n = len(v)
    v = np.vstack([v,corners])
    v[:,1] -= g["floor"]
    rigid = np.r_[bound,np.arange(n,n+4)]
    Q = np.array(quads,np.int64)
    # Exterior cycle of the joined polygons. The directed sides shared
    # with the case or another element cancel, including H0 shoulders.
    left = sorted((j for j in bound if v[j,0]<x+LX/2),key=lambda j:-v[j,1])
    right = sorted((j for j in bound if v[j,0]>x+LX/2),key=lambda j:v[j,1])
    cycle = [n,n+1,*right,n+2,n+3,*left]
    edges = set()
    for seq in [*Q.tolist(),cycle]:
        for i,j in zip(seq,seq[1:]+seq[:1]):
            if (j,i) in edges:
                edges.remove((j,i))
            else:
                edges.add((i,j))
    link = dict(edges)
    ring = [n]
    while link[ring[-1]]!=n:
        ring.append(link[ring[-1]])
        assert len(ring)<=len(edges)
    assert len(ring)==len(link)==len(edges)
    return v, np.array(widths),Q,rigid,np.array(ring,np.int64),np.zeros(len(Q))

def mesh(g, div=1):
    v,w,Q,rigid,ring,omit = grid(g, div)
    tri = Q[:,[[0,1,2],[2,3,0],[1,2,3],[3,0,1]]].reshape(-1,3)
    u = v[tri]
    D = u[:,1:]-u[:,:1]
    area = np.linalg.det(D)/2
    assert area.min()>0
    inv = np.linalg.inv(D)
    grad = np.ascontiguousarray(inv.transpose(0,2,1))
    # Each of two triangulations has weight 1/2. Width linear in X,
    # mass-lumped by exact first moments of both phases on every triangle.
    width = w[tri]-np.repeat(omit,4)[:,None]
    assert width.min()>0
    V = area*width.mean(1)/2
    Nv = area[:,None]*(width+width.sum(1,keepdims=True))/24
    mag = np.zeros((2,len(tri)))
    Nm = np.zeros_like(Nv)
    faces = sh.polygons(u)
    for k,pts in enumerate(g["cores"]):
        body = sh.Polygon(pts-[0,g["floor"]])
        clip = sh.intersection(faces,body)
        mag[k] = sh.area(clip)*g["core_width"]/2
        j = mag[k]>0
        r = sh.get_coordinates(sh.centroid(clip[j]))-u[j,0]
        uv = np.einsum("ki,kij->kj",r,inv[j])
        Nm[j] += mag[k,j,None]*np.c_[1-uv.sum(1),uv]
    rho = np.array(C["rho_kg_m3"])*.001
    lump = (Nv-Nm)*rho[0]+Nm*rho[1]
    m = np.bincount(tri.ravel(),lump.ravel(),minlength=len(v))
    assert np.allclose(mag.sum(1),g["volumes"],atol=1e-8,rtol=0)
    assert abs(V.sum()-sum(g["volumes"])-g["gel"])<1e-7
    assert abs(m.sum()-rho[0]*g["gel"]-rho[1]*sum(g["volumes"]))<1e-7
    # Sheet-resultant material integrals, in mg mm^2/s^2 after multiplying by stress.
    E = np.array(C["E_Pa"])*1e3
    Ev = E[0]*V+(E[1]-E[0])*mag.sum(0)
    G = Ev/(2*(1+C["nu"]))
    K = Ev/(3*(1-2*C["nu"]))
    Kq = K.reshape(-1,4).sum(1)
    Aq = area.reshape(-1,4).sum(1)/2
    # Volumetric energy per Q4 macrocell is 1/2 * Kq * (Jbar - 1)^2.
    alpha = C["bulk_local_fraction"]
    bulk = np.c_[.5/Aq,(1-alpha)*Kq]
    coeff = np.c_[G,1e3*V*C["eta_Pa_s"],(mag[0]-mag[1])*C["M_A_m"]*1e3,
                  area*.5*np.repeat(1/Aq,4),alpha*K]
    # Include the mass of nodes tied to the rigid module, not just the bare package.
    mb = C["mass_mg"]
    cg = v[-4:].mean(0)
    M = m[rigid].sum()+mb
    R = (m[rigid]@v[rigid]+mb*cg)/M
    inertia = mb*((LX**2+LY**2)/12+np.sum((cg-R)**2))+m[rigid]@np.sum((v[rigid]-R)**2,axis=1)
    free = np.setdiff1d(np.arange(len(v)),rigid)
    assert np.all(m[free]>0)
    grounded = np.intersect1d(free,ring)
    # Only used to accumulate the physical CM, never for the rigid dynamics.
    mview = m.copy()
    mview[-4:] = mb/4
    return dict(v=v,q=Q,tri=tri,grad=grad,pr=coeff,bulk=bulk,m=m,
                free=free,rigid=rigid,ring=ring,grounded=grounded,
                R=R,M=M,I=inertia,view=mview,vol=V,mag=mag)

def stability(a):
    """Linear undamped stiffness and Kelvin viscosity, rigid attachment held free
    for a conservative high-frequency estimate (ignore the heavy bay inertia).
    Find dt for spectral radius of M^-1/2 (dt^2 K + 2 dt D) M^-1/2 below 4.
    """
    from scipy.sparse import coo_matrix
    from scipy.sparse.linalg import eigsh
    n = len(a["v"])-4
    tri = a["tri"]
    ij = (2*tri[:,:,None]+np.arange(2)).reshape(-1,6)
    p = a["pr"]
    d = a["grad"]
    d = np.concatenate((-d.sum(1,keepdims=True),d),axis=1)
    B = np.zeros((len(d),3,6))
    B[:,0,::2],B[:,1,1::2] = d[:,:,0],d[:,:,1]
    B[:,2,::2],B[:,2,1::2] = d[:,:,1]/np.sqrt(2),d[:,:,0]/np.sqrt(2)
    div = B[:,0]+B[:,1]
    D = 2*B.transpose(0,2,1)@B
    def assemble(m,ix):
        i,j = np.broadcast_arrays(ix[:,:,None],ix[:,None,:])
        return coo_matrix((m.ravel(),(i.ravel(),j.ravel())),shape=(2*n,2*n)).tocsr()
    H = assemble((D-(2/3)*div[:,None,:]*div[:,:,None])*p[:,0,None,None],ij)
    H += assemble(div[:,None,:]*div[:,:,None]*p[:,4,None,None],ij)
    bv = (p[:,3,None]*div).reshape(-1,24)
    H += assemble(a["bulk"][:,1,None,None]*bv[:,None,:]*bv[:,:,None],ij.reshape(-1,24))
    V = assemble(D*p[:,1,None,None],ij)
    scale = np.repeat(a["m"][:-4]**-.5,2)
    def top(matrix):
        h = matrix.multiply(scale[:,None]).multiply(scale[None,:]).tocsr()
        return eigsh(h,k=1,which="LA",return_eigenvectors=False,
                     v0=np.random.default_rng(138).normal(size=h.shape[0]),tol=2e-5)[0]
    k,d = top(H),top(V)
    return float(4/(np.sqrt(d*d+4*k)+d))

if __name__=="__main__":
    from geometry import baseline, birth
    for geom in [birth()[1],baseline()]:
        for n in [1,2]:
            a = mesh(geom,n)
            print(n,len(a["v"]),len(a["tri"]),a["m"].sum(),a["mag"].sum(1),
                  a["view"]@a["v"]/a["view"].sum(),stability(a)*1e6)
