"""Continuous reference geometry in mm. No dependence on the FE mesh."""
from pathlib import Path
import json, os
from collections import Counter
import numpy as np
from shapely.geometry import Polygon, box
from shapely.ops import unary_union

ROOT = Path(__file__).resolve().parent
OUT = ROOT / os.getenv("MAG007_OUT", "study")
def read(p):
    return json.loads(Path(p).read_text(encoding="utf8"))

def native(x):
    if isinstance(x, np.ndarray):
        return x.tolist()
    if isinstance(x, np.generic):
        return x.item()
    raise TypeError(type(x))

def save(p, obj):
    p.parent.mkdir(exist_ok=True, parents=True)
    tmp = p.with_suffix(".part")
    tmp.write_text(json.dumps(obj, default=native, ensure_ascii=False, indent=1,
                              allow_nan=False) + "\n", encoding="utf8")
    tmp.replace(p)

C = read(ROOT/"config.json")
N = 7
CW = C["core_width_mm"]
GEL_VOL, MAG_VOL = C["materials_mm3"]
SIZE = MAG_VOL/180
LX, LY, LZ = C["module_xyz_mm"]
AX, AZ = C["aperture_xz_mm"]
# z = L, cut, case floor, 14 heights, 14 widths, 14 ordinates,
#     V+, (x,y,length,rise,taper) for each magnet, in fixed drawing coordinates.
BLOCKS = {"body":[0,*range(3,17)], "width":list(range(17,31)),
          "belly":list(range(31,45)), "bay":[1,2], "cores":list(range(45,56))}
SCALE = np.r_[.82,.92,.85,np.full(14,.96),np.full(14,.6),np.full(14,.81),
              .072*MAG_VOL,np.tile([.94,.62,.97,.86,.20],2)]

def prism(x, b, t, w):
    return np.stack(np.broadcast_arrays(x,b,t,w), axis=1).astype(float)

def outline(a):
    return np.vstack((a[:,[0,1]], a[::-1][:,[0,2]]))

def integral(a):
    # Exact integral of two piecewise-linear factors.
    x,b,t,w = a.T
    h = t-b
    return np.diff(x) @ ((2*h[:-1]+h[1:])*w[:-1]+(h[:-1]+2*h[1:])*w[1:])/6

def magnet(z, vol, width=CW):
    x,y,l,d,u = z
    if l <= 0:
        raise ValueError("length")
    t = vol/(width*l)
    h = t*np.array([1-u,1+u])
    if h.min() < .8:
        raise ValueError("core_thickness")
    mid = y+np.array([-.5,.5])*d
    return outline(prism(x+np.array([-.5,.5])*l,mid-h/2,mid+h/2,width))

def baseline():
    a = [prism([0,11],0,5,6.5),prism([11,13.5],1.7,3.3,6.5),
         prism([31.5,34],1.3,3.7,6.5),prism([34,45],0,5,6.5)]
    return check(a, [magnet([x,2.5,9,0,0],90,4) for x in [5.5,39.5]], [13.5,0],4,(600,180))

def shell(z):
    L,x,y = z[:3]
    if L+LX>50 or min(x,L-x)<1.01:
        raise ValueError("span")
    h,w,b = z[3:45].reshape(3,2,N)
    if w.min()<CW+2 or w.max()>16 or h.min()<=0:
        raise ValueError("width_height")
    spans = [(0,x),(x+LX,L+LX)]
    left,right = [prism(np.linspace(l,r,N),u,u+v,s) for (l,r),u,v,s in zip(spans,b,h,w)]
    mid = np.vstack((left[-1],right[0]))
    arms = [left,mid,right]
    # Through the local opening below the package, both lateral rails remain.
    aperture = AX*AZ*(y-mid[:,1].mean())
    factor = (GEL_VOL+MAG_VOL+LX*LY*LZ+aperture)/sum(map(integral,arms))
    for a in arms:
        a[:,2] = a[:,1] + factor*(a[:,2]-a[:,1])
        if min(a[:,2]-a[:,1])<1 or Polygon(outline(a)).buffer(-.499999).geom_type!="Polygon":
            raise ValueError("bridge")
    if min(mid[:,3])<LZ+2 or max(mid[:,1])>y-1 or min(mid[:,2])<y+LY+1:
        raise ValueError("coat")
    # At the package ends also certify the full 1 mm offset in XY and Z.
    for a in (left,right):
        xx = np.clip(a[:,0],x-1,x+LX+1)
        xx = np.clip(xx,a[0,0],a[-1,0])
        if np.min(np.interp(xx,a[:,0],a[:,3]))<LZ+2:
            raise ValueError("coat_z")
    if outline_all(arms).boundary.distance(box(x,y,x+LX,y+LY))<1:
        raise ValueError("coat_xy")
    return arms

def outline_all(arms):
    return Polygon(outline(np.vstack([arms[0],arms[1][1:],arms[2][1:]])))

def decode(z):
    z = np.asarray(z)
    a = shell(z)
    if not 30*SIZE<=z[45]<=150*SIZE:
        raise ValueError("allocation")
    cores = [magnet(z[46:51],z[45]),magnet(z[51:56],MAG_VOL-z[45])]
    return check(a, cores, z[1:3])

def check(arms, cores, case, width=CW, target=(GEL_VOL,MAG_VOL)):
    x,y = case
    cabin = box(x,y,x+LX,y+LY)
    embedded = len(arms)==3
    if embedded:
        body = outline_all(arms)
        # Exclude the package and the centered through-opening in the midplane.
        cut = box(x+(LX-AX)/2,-20,x+(LX+AX)/2,y)
        soft = body.difference(cabin.union(cut))
        hole = AX*AZ*(y-arms[1][:,1].mean())
        removed = LX*LY*LZ+hole
    else:
        soft = unary_union([Polygon(outline(a)) for a in arms])
        body = soft.union(cabin)
        removed = hole = 0.
    if (not body.is_valid or body.geom_type!="Polygon" or body.interiors or
        body.bounds[3]-body.bounds[1]>16 or body.bounds[2]-body.bounds[0]>50):
        raise ValueError("assembly")
    p,q = map(Polygon,cores)
    if not soft.contains(p) or not soft.contains(q):
        raise ValueError("outside")
    # Conservative 3D certificate using the minimum width of the entire body.
    edge = min(soft.boundary.distance(r) for r in (p,q))
    side = min((a[:,3].min()-width)/2 for a in arms)
    gap = p.distance(q)
    if min(edge,side)<1-1e-10 or gap<2:
        raise ValueError("cover")
    vol = np.array([r.area*width for r in (p,q)])
    gel = sum(map(integral,arms))-removed-sum(vol)
    assert abs(gel-target[0])<1e-8 and abs(sum(vol)-target[1])<1e-8
    coat = None if not embedded else dict(bottom=y-arms[1][:,1].max(),
                    top=arms[1][:,2].min()-y-LY,side=(arms[1][:,3].min()-LZ)/2,
                    xy=body.boundary.distance(cabin),aperture_mm3=hole)
    return dict(arms=arms, cores=cores, core_width=width, coat=coat, bay=np.array([x,y]), floor=body.bounds[1],
                spans=np.r_[body.bounds[2], body.bounds[3]-body.bounds[1], max(LZ,max(a[:,3].max() for a in arms))],
                cmag=np.array([[r.centroid.x,r.centroid.y] for r in (p,q)]),
                volumes=vol, gel=gel, cover_xy=edge, cover_z_lower=side, gap=gap,
                bridge=min(min(a[:,2]-a[:,1]) for a in arms))

def draw(r):
    # Random packing of THREE items along X. Both core orders, and both
    # cores on one side of the case, are allowed. No foot/contact labels.
    L = r.uniform(28.,32.)
    v = MAG_VOL*r.uniform(.32,.68)
    lengths = np.r_[v,MAG_VOL-v]/(CW*r.uniform(5.65,7.6,2))
    extra = L-sum(lengths)-4
    if extra<=0:
        raise ValueError("packing")
    order = r.permutation(3)
    free = r.dirichlet([2]*4)*extra
    loc = np.empty(3)
    x = 0.
    for j,k in enumerate(order):
        x += free[j]
        if k==2:
            loc[k] = x
            x += LX
        else:
            loc[k] = x+1+lengths[k]/2
            x += 2+lengths[k]
    w = r.uniform(12.6,15.85,14)
    w[[5,6,7,8]] = r.uniform(15.15,15.88,4)
    h = r.uniform(.91,1.09,14)
    b = r.uniform(.0,1.35,14)
    y = r.uniform(2.15,3.3)
    z = np.r_[L,loc[2],y,h,w,b,v,np.zeros(10)]
    a = shell(z)
    # Set the dimensional height coordinates once. Subsequent core moves
    # cannot enter the formula for the shell, the bay or the volume multiplier.
    z[3:17] = np.concatenate([u[:,2]-u[:,1] for u in a[::2]])
    for j,l in enumerate(lengths):
        u = a[2*int(loc[j]>loc[2])]
        ym = np.interp(loc[j],u[:,0],(u[:,1]+u[:,2])/2)
        z[46+5*j:51+5*j] = [loc[j],ym+r.uniform(-.85,.85),l,r.uniform(-1.25,1.25),r.uniform(-.12,.12)]
    return z

def birth():
    r = np.random.default_rng(C["seed"])
    reject = Counter()
    for i in range(10000):
        try:
            z = draw(r)
            g = decode(z)
        except ValueError as e:
            reject[str(e)]+=1
            continue
        return z, g, dict(attempt=i+1,rejected=reject)
    raise RuntimeError(reject)

def swap_test(z):
    g = decode(z)
    for amount in [.2,-.2,.1,-.1,.05,-.05,.01,-.01]:
        zz = z.copy()
        zz[46] += amount
        try:
            h = decode(zz)
        except ValueError:
            continue
        assert all(np.array_equal(a,b) for a,b in zip(g["arms"],h["arms"]))
        assert np.array_equal(g["bay"],h["bay"])
        assert np.array_equal(g["cores"][1],h["cores"][1])
        a,b = [Polygon(u["cores"][0]) for u in (g,h)]
        lost,gain = a.difference(b).area*CW,b.difference(a).area*CW
        assert abs(lost-gain)<1e-9 and lost>0
        return dict(dx=amount,core_to_gel=lost,gel_to_core=gain,max_boundary_delta=0.,
                    before=g["cores"][0],after=h["cores"][0])
    raise RuntimeError("swap failed")

if __name__=="__main__":
    z,g,info = birth()
    print(info,swap_test(z))
    print(g)
    print("H0",baseline())
