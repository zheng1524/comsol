"""Build exact B-rep meshes from the frozen reference section, then slice the exported STLs."""
import os
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
from xml.etree import ElementTree as ET
import json
import numpy as np
from scipy import ndimage
from solid import ROOT,C
from fields import decode
from review import DATA,dump

TOOLS = ROOT.parents[1]/"tools"
sys.path.insert(0,str(TOOLS))
import print_geometry as pg
import check_print_slices as cs
RESERVE = "--reserve" in sys.argv
DEST = ROOT/"output"/("reserve" if RESERVE else "print")
SLICER = Path(os.environ.get("SLIC3R",str(Path(os.environ.get("LOCALAPPDATA","."))/
              "MagneticCrawling/tools/Slic3r-1.3.0/Slic3r-console.exe")))

def solid_grid(axes,inside):
    """Each boundary rectangle is emitted once. Coordinate compression keeps small gaps exact."""
    xx,yy,zz = [np.array(sorted(set(np.round(x,5)))) for x in axes]
    xc,yc,zc = [(v[:-1]+v[1:])/2 for v in (xx,yy,zz)]
    mask = inside(*np.meshgrid(xc,yc,zc,indexing="ij"))
    vertices,faces,idx = [],[],{}
    for c in np.argwhere(mask):
        for axis in range(3):
            tangent = (axis+1)%3
            binormal = (axis+2)%3
            for sign in [-1,1]:
                adj = c.copy()
                adj[axis] += sign
                if 0<=adj[axis]<mask.shape[axis] and mask[tuple(adj)]:
                    continue
                ids = []
                for a,b in [(0,0),(1,0),(1,1),(0,1)]:
                    t = c.copy()
                    t[axis] += int(sign>0)
                    t[tangent] += a
                    t[binormal] += b
                    p = (xx[t[0]],yy[t[1]],zz[t[2]])
                    if p not in idx:
                        idx[p] = len(vertices)
                        vertices.append(p)
                    ids.append(idx[p])
                i,j,k,l = ids[::sign]
                faces.extend([(i,j,k),(i,k,l)])
    return np.array(vertices,dtype=float),np.array(faces),mask,(xx,yy,zz)

def coupon():
    # Each value is a per-side allowance. The step at the top left identifies column zero.
    x,y = [0,1,24],[0,11,12]
    windows = []
    for i,clearance in enumerate((0.,.05,.10,.15)):
        for cy,(w,h) in zip((3,9),C["module_wh_cells"]):
            cx = 3+i*6
            a,b = cx-w/2-clearance,cx+w/2+clearance
            p,q = cy-h/2-clearance,cy+h/2+clearance
            x.extend([a,b])
            y.extend([p,q])
            windows.append([a,b,p,q])
    def inside(X,Y,Z):
        keep = ~((X<1)&(Y>11))
        for a,b,c,d in windows:
            keep &= ~((X>a)&(X<b)&(Y>c)&(Y<d))
        return keep
    return solid_grid((x,y,[0,3]),inside)

def mold(tags):
    # 3 mm border around the full design domain. Through-core islands are bonded to the base.
    def inside(x,y,z):
        ii,jj = (x-3).astype(int),(y-3).astype(int)
        cavity = np.isin(tags[jj.clip(0,7),ii.clip(0,23)],(1,2))
        return ~((x>=3)&(x<27)&(y>=3)&(y<11)&cavity&(z>2))
    return solid_grid((range(31),range(15),[0,2,5]),inside)

def verify_tool(name,source):
    v,f,mask,(x,y,z) = source
    stl = DEST/(name+".stl")
    pg.write_stl(stl,v,f)
    area = np.einsum("ijk,i,j->k",mask,np.diff(x),np.diff(y))
    volume = float(area@np.diff(z))
    pg.inspect_file(stl,{name:volume})
    env = {**os.environ,"LC_ALL":"C","LANG":"C","LC_CTYPE":"C"}
    logs = []
    with TemporaryDirectory() as folder:
        path = Path(folder)/"check.svg"
        subprocess.run([str(SLICER),"--export-svg","--dont-arrange","--layer-height","0.2",
            "--first-layer-height","0.2","--output",str(path),str(stl.resolve())],
            env=env,cwd=folder,timeout=60,capture_output=True,check=True)
        layers = ET.parse(path).getroot().findall("{*}g")
        assert len(layers)==round(z[-1]/.2)
        for k,layer in enumerate(layers):
            h = (k+.5)*.2
            band = np.searchsorted(z,h)-1
            polys = []
            for p in layer.findall("{*}polygon"):
                sign = {"contour":1,"hole":-1}[p.get(cs.SLIC3R+"type")]
                pts = [tuple(map(float,t.split(","))) for t in p.attrib["points"].split()]
                polys.append((sign,pts))
            actual = sum(sign*cs.area(pts) for sign,pts in polys)
            assert abs(actual-area[band])<.0005,(name,k,actual,area[band])
            for i,j in np.ndindex(mask.shape[:2]):
                cx,cy = (x[i]+x[i+1])/2,(y[j]+y[j+1])/2
                total = sum(sign*cs.inside(cx,cy,pts) for sign,pts in polys)
                assert total==int(mask[i,j,band]),(k,i,j)
            logs.append(round(actual,5))
    return dict(size_mm=np.ptp(v,axis=0).tolist(),volume_mm3=round(volume,5),layer_areas_mm2=logs,
                layers=len(logs),strict_read=True,matched_sections=True,sha256=pg.file_hash(stl))

def loops(mask):
    # Boundary edges with material on their left, outer contours CCW and holes CW.
    edges = {}
    for j,i in np.argwhere(mask):
        ring=[(i,j),(i+1,j),(i+1,j+1),(i,j+1),(i,j)]
        for a,b in zip(ring,ring[1:]):
            if (b,a) in edges:
                del edges[b,a]
            else:
                edges[a,b] = True
    nxt = dict(edges.keys())
    assert len(nxt)==len(edges)
    while nxt:
        p = min(nxt)
        ring = [p]
        while True:
            p = nxt.pop(p)
            if p==ring[0]:
                break
            ring.append(p)
        x = np.array(ring)
        d = np.roll(x,-1,axis=0)-x
        yield x[np.any(d!=np.roll(d,1,axis=0),axis=1)]

def drawing_dxf(a):
    cols = np.indices(a.shape)[1]
    sets = [("BODY",np.isin(a,[1,2])),("SOFT",a==1),("MAG_X_POS",(a==2)&(cols<12)),
            ("MAG_X_NEG",(a==2)&(cols>=12)),("BATTERY",a==3),("PCB",a==4)]
    pairs = [(0,"SECTION"),(2,"HEADER"),(9,"$ACADVER"),(1,"AC1015"),(9,"$INSUNITS"),(70,4),
             (0,"ENDSEC"),(0,"SECTION"),(2,"ENTITIES")]
    handle = 256
    for name,mask in sets:
        area = 0
        for points in loops(mask):
            handle += 1
            pairs.extend([(0,"LWPOLYLINE"),(5,f"{handle:X}"),(100,"AcDbEntity"),(8,name),
                          (100,"AcDbPolyline"),(90,len(points)),(70,1)])
            for x,y in points:
                pairs.extend([(10,float(x)),(20,float(y))])
            x,y = points.T
            area += (x@np.roll(y,-1)-y@np.roll(x,-1))/2
        assert area==mask.sum()
    pairs.extend([(0,"ENDSEC"),(0,"EOF")])
    path = DEST/"section_mm.dxf"
    path.write_text("".join(f"{code}\n{value}\n" for code,value in pairs),encoding="ascii")
    sys.path.insert(0,str(ROOT/"tmp"/"vendor"))
    import ezdxf
    doc = ezdxf.readfile(str(path))
    # Ensure CAD layer names/colors exist even on readers that ignore implicit layers.
    for (name,_),colour in zip(sets,[7,4,1,30,5,6]):
        if name not in doc.layers:
            doc.layers.add(name,color=colour)
    doc.saveas(str(path))
    doc = ezdxf.readfile(str(path))
    audit = doc.audit()
    assert doc.units==4 and not audit.errors and not audit.fixes
    checked = {}
    for name,mask in sets:
        area = 0.
        for line in doc.modelspace().query(f'LWPOLYLINE[layer=="{name}"]'):
            assert line.closed
            x,y = np.asarray(line.get_points("xy")).T
            area += (x@np.roll(y,-1)-y@np.roll(x,-1))/2
        assert area==mask.sum()
        checked[name] = area
    return checked

def main():
    src = DATA/("reserve.json" if RESERVE else "selected.json")
    cfg = ROOT/"config.json"
    rec = json.loads(src.read_text())
    a,verify = decode(rec["genome"])
    assert verify["design_sha"]==rec["design_sha"] and verify["geometry"]=="ok"
    directory = pg.export(src,cfg,DEST)
    subprocess.run([sys.executable,str(TOOLS/"check_print_slices.py"),str(src),"--config",str(cfg),
        "--model",str(directory),"--slicer",str(SLICER),"--report",str(directory/"slices.json")],
        timeout=180,check=True)
    aux = dict(digest=rec["design_sha"],dxf_area_mm2=drawing_dxf(a),fit_coupon=verify_tool("fit_coupon",coupon()),
               open_mold=verify_tool("open_mold",mold(a)))
    assert aux["open_mold"]["volume_mm3"]==30*14*5-270
    dump(DEST/"tooling_check.json",aux)
    dump(DEST/"reference.json",{k:verify[k] for k in ("labels","module_origins","volumes_mm3","design_sha")})
    print(directory,aux)

if __name__=="__main__":
    main()
