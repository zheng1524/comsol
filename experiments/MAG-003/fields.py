"""Implicit bivariate scores and an exact, deterministic allocation on the material lattice."""
from hashlib import sha256
import numpy as np
from scipy import ndimage as nd
from solid import C

Y,X = np.indices((C["ny"],C["nx"]))+.5
# Analytic backbone: vertical offset, tilt, curvature; magnetic gradient and convexity; layout.
# A bank of shared Gaussians, each (cx,cy,sx,sy,w_body,w_magnet). Units mm.
BANK = [[float(x),float(y),4.0,2.2,0.,0.] for y in (2,6) for x in (3,9,15,21)]
BANK = [BANK[k] for k in (0,2,5,7,1,3,4,6)]

def scores(d,x=X,y=Y):
    p = np.asarray(d["p"])
    u,v = (x-12.)/12.,(y-3.2)/3.
    axis = 3.2+1.5*p[0]+2.6*p[1]*u+2.6*p[2]*(1-2*u*u)
    body = -.5*(y-axis)**2
    mag = p[3]*u+p[4]*v+p[5]*(2*u*u-1)
    for cx,cy,sx,sy,wa,wm in d["basis"]:
        phi = np.exp(-.5*(((x-cx)/sx)**2+((y-cy)/sy)**2))
        body += 2.*wa*phi
        mag += wm*phi
    return body,mag

def fixed(p):
    n = (len(p)-10)//2
    assert n in (0,4,8) and len(p)==10+2*n
    return dict(p=list(map(float,p[:10])),basis=[b[:4]+list(map(float,w)) for b,w in
                zip(BANK[:n],np.asarray(p[10:]).reshape(-1,2),strict=True)])

def check(a):
    full = a>0
    blocks = nd.minimum_filter(full.astype(int),size=2,mode="constant")[1:,1:].astype(bool)
    if nd.label(full)[1]!=1:
        return "island"
    cover = nd.binary_dilation(np.pad(blocks,((0,1),(0,1))),np.ones((2,2)),origin=-1)
    if not np.array_equal(cover,full) or nd.label(blocks)[1]!=1:
        return "neck"
    # A diagonal-only material touch produces ambiguous part interfaces in the 3MF.
    for mask in (a==1,(a==2)&(X<12),(a==2)&(X>=12)):
        tl,tr,bl,br = mask[:-1,:-1],mask[:-1,1:],mask[1:,:-1],mask[1:,1:]
        if ((tl==br)&(tr==bl)&(tl!=tr)).any():
            return "diagonal"
    return "ok"

def decode(d):
    p = np.asarray(d["p"])
    assert p.shape==(10,) and abs(p).max()<=1+1e-10
    xy = np.asarray(C["module_origins"])+np.rint(p[6:].reshape(2,2)*C["layout_travel_cells"]).astype(int)
    a = np.zeros(X.shape,np.uint8)
    for k,((x,y),(w,h)) in enumerate(zip(xy,C["module_wh_cells"]),3):
        assert x>=1 and x+w<C["nx"] and y>=1 and y+h<C["ny"] and not a[y:y+h,x:x+w].any()
        a[y:y+h,x:x+w] = k
    reserved = nd.binary_dilation(a>0,np.ones((3,3))) & (a==0)
    a[reserved] = 1
    occ,mag = scores(d)
    free = np.flatnonzero(a==0)
    count = C["soft_cells"]+C["mag_cells"]-int(reserved.sum())
    chosen = free[np.argsort(-occ.flat[free],kind="stable")[:count]]
    a.flat[chosen] = 1
    chosen.sort()
    a.flat[chosen[np.argsort(-mag.flat[chosen],kind="stable")[:C["mag_cells"]]]] = 2
    assert np.bincount(a.ravel()).tolist()==[94,58,32,6,2]
    return a,dict(design_sha=sha256(a.tobytes()).hexdigest(),module_origins=xy.tolist(),labels=a.tolist(),
                  volumes_mm3=[174,96,18,6],geometry=check(a),genome=d)
