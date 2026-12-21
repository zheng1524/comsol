"""Geometric diagnostic only. Never import this in the optimizer.
Usage: python audit_shapes.py U0 design.json
The JSON stores cumulative body, plus, minus, pose arrays as in zero(g).
The query callback may be replaced if the executor changes the basis.
"""
import json
import sys
import numpy as np
from implicit_reference import SEEDS, DIMS, PORT, rows, zero, fields


def sample(g, spacing=1.1):
    """Seed surface quadrature. Skip the opening, port wall and contact edges."""
    a = rows(g)
    x,b,t,w = a.T
    l,h,z = DIMS
    bx,by = g['bay']
    r = np.linspace(0,1,len(g['arms'][0]))
    f = r*r*(3-2*r)
    plan = np.diff(x) @ ((w[:-1]+w[1:])/2)
    table = []

    def patch(key,face,axis,sgn,p00,p10,p01,p11):
        # Bilinear face parameterization. Tangents and areas are in mm.
        p00,p10,p01,p11 = map(np.asarray,(p00,p10,p01,p11))
        def marks(p1,p2):
            k = max(2,int(np.ceil(np.linalg.norm(p1-p2)/spacing)))
            return (np.arange(k)+.5)/k
        u,v = np.meshgrid(marks(p00,p10),marks(p00,p01))
        u,v = u.ravel()[:,None],v.ravel()[:,None]
        p = (1-u)*((1-v)*p00+v*p01)+u*((1-v)*p10+v*p11)
        du = (1-v)*(p10-p00)+v*(p11-p01)
        dv = (1-u)*(p01-p00)+u*(p11-p10)
        n = np.cross(du,dv)
        weights = np.linalg.norm(n,axis=1)/len(p)
        n *= (sgn*np.sign(n[:,axis])/np.linalg.norm(n,axis=1))[:,None]
        # The historical six actions are *only* columns for post-hoc regression.
        D = np.zeros((len(p),6))
        if key=='envelope' and axis==1:
            D[:,0] = n[:,1]*np.interp(p[:,0],x,np.r_[f[::-1],0*f])
            D[:,1] = n[:,1]*np.interp(p[:,0],x,np.r_[0*f,f])
            if sgn==1:
                D[:,5] = n[:,1]*np.prod(PORT)/plan
        if key in ('plus','minus'):
            k = int(key=='minus')
            poly = g['cores'][k]
            D[:,2+k] = n[:,0]
            if axis==1:
                D[:,4] = (1-2*k)*sgn*n[:,1]/(2*g['core_width']*(poly[1][0]-poly[0][0]))
        if key=='box':
            D[:,5] = n[:,1]
        keep = np.ones(len(p),dtype=bool)
        if key in ('envelope','box') and face=='bottom':
            keep &= ~((abs(p[:,0]-bx-l/2)<=PORT[0]/2)&(abs(p[:,2])<=PORT[1]/2))
        table.append((p[keep],n[keep],weights[keep],D[keep],np.repeat(key,keep.sum())))

    def sweep(key,data):
        # Section corners: lower near, upper near, lower far, upper far.
        rings = [np.array([[xx,yy,zz] for zz in (-ww/2,ww/2) for yy in (bb,tt)])
                 for xx,bb,tt,ww in data]
        for a0,a1 in zip(rings,rings[1:]):
            for label,axis,sgn,i,j in [('top',1,1,1,3),('bottom',1,-1,0,2),
                                       ('near',2,-1,0,1),('far',2,1,2,3)]:
                patch(key,label,axis,sgn,a0[i],a1[i],a0[j],a1[j])
        patch(key,'left',0,-1,*rings[0])
        patch(key,'right',0,1,*rings[-1])

    sweep('envelope',a)
    for k,key in enumerate(('plus','minus')):
        poly = np.array(g['cores'][k])
        sweep(key,[[poly[i,0],poly[i,1],poly[3-i,1],g['core_width']] for i in (0,1)])
    sweep('box',[[xx,by,by+h,z] for xx in (bx,bx+l)])
    return tuple(np.concatenate(col) for col in zip(*table))


def residual(p,n,w,D,d,noise_mm=1e-6):
    """Area-weighted RMS after removing rigid motion, then old tangent modes."""
    def resid(A,y):
        sw = np.sqrt(w/w.sum())
        y,A = sw*y,sw[:,None]*A
        return float(np.linalg.norm(y-A@np.linalg.lstsq(A,y,rcond=1e-10)[0]))
    G = np.column_stack((n,np.cross(p-np.average(p,axis=0,weights=w),n)))
    motion = resid(G,d)
    other = resid(np.column_stack((G,D)),d)
    return dict(rms_after_pose_mm=motion,rms_outside_old_modes_mm=other,
                outside_rms_ratio=None if motion<=noise_mm else float(other/motion))


def compare(name,q,spacing=1.1,reach=1.,noise_mm=1e-6,query=None):
    """Measure small final displacements against the initial seed.
    Finds a local zero by a normal ray, excludes missing/ambiguous crossings.
    For larger changes inspect correspondence and use local surface registration.
    """
    g = SEEDS[name]
    p,n,w,D,tag = sample(g,spacing)
    if query is None:
        query = lambda points: fields(points,g,q)
    def probe(t):
        vals = query(p+np.asarray(t).reshape(-1,1)*n)
        out = np.empty(len(p))
        for key in np.unique(tag):
            hit = tag==key
            out[hit] = vals[key][hit]
        return out, vals['port']
    ts = np.linspace(-reach,reach,9)
    F = np.stack([probe(t)[0] for t in ts])
    inside = F>=0.
    cross = inside[:-1] & ~inside[1:]
    ok = (cross.sum(0)==1) & ((inside[1:]!=inside[:-1]).sum(0)==1)
    ix = cross.argmax(0)
    lo,hi = ts[ix],ts[ix+1]
    for _ in range(24):
        mid = (lo+hi)/2
        on = probe(mid)[0]>=0.
        lo,hi = np.where(on,mid,lo),np.where(on,hi,mid)
    d = (lo+hi)/2
    _,port = probe(d)
    ok &= ~((tag=='envelope') & (port>=0))
    if not ok.any():
        raise ValueError('no matching surfaces')
    report = residual(p[ok],n[ok],w[ok],D[ok],d[ok],noise_mm)
    report['area_coverage'] = {key:float(w[ok & (tag==key)].sum()/w[tag==key].sum())
                               for key in np.unique(tag)}
    # Attribute residuals separately so a moving package cannot be mistaken
    # for free deformation of the body. Remove pose within each soft part.
    report['within_part'] = {}
    for part in ('envelope','plus','minus'):
        hits = ok & (tag==part)
        if hits.sum()>=12:
            report['within_part'][part] = residual(
                p[hits],n[hits],w[hits],D[hits],d[hits],noise_mm)
    return report


if __name__=='__main__':
    if len(sys.argv)==1:
        for name,g in SEEDS.items():
            p,n,w,D,keys = sample(g)
            f = fields(p,g,zero(g))
            for k in np.unique(keys):
                assert np.max(abs(f[k][keys==k]))<1e-9
            assert residual(p,n,w,D,D@np.arange(6.))['rms_outside_old_modes_mm']<1e-9
            print(name,'seed surface quadrature and regression OK;',len(p),'samples')
    else:
        with open(sys.argv[2],encoding='utf-8') as inp:
            q = {k:np.asarray(v,dtype=float) for k,v in json.load(inp).items()}
        print(json.dumps(compare(sys.argv[1],q),indent=2))
