"""Export a frozen crawling label map at nominal dimensions (STL in mm and 3MF)."""
import argparse
from collections import Counter
from hashlib import sha256
import json
from importlib.metadata import version
from pathlib import Path
import struct
from tempfile import TemporaryDirectory
from xml.sax.saxutils import escape

import lib3mf
import numpy as np

WRAPPER = lib3mf.get_wrapper()
COLORS = {"soft": (54, 157, 143), "mag_plus_x": (183, 57, 64), "mag_minus_x": (232, 135, 45)}
NAMES = ["void", "soft", "magnetic", "battery", "PCB"]


def file_hash(path):
    return sha256(path.read_bytes()).hexdigest()


def validate(record, cfg):
    a = np.asarray(record["labels"])
    if a.shape != (cfg["ny"], cfg["nx"]) or not np.issubdtype(a.dtype, np.integer) or not np.isin(a, range(5)).all():
        raise ValueError("Invalid material lattice or labels")
    if cfg["nx"] % 2:
        raise ValueError("Opposing magnetization needs a cell-aligned midplane")
    if cfg.get("magnetic_pattern") != (
        "material left/right opposing x; rotating elliptical uniform field, x amplitude 0.5 B and y amplitude B"
    ):
        raise ValueError("Unrecognized magnetization rule; specify its material-coordinate mapping")
    if len(cfg["module_wh_cells"]) != 2 or len(record["module_origins"]) != 2:
        raise ValueError("Expected one complete battery and one complete PCB")
    if sha256(a.astype("uint8").tobytes()).hexdigest() != record["design_sha"]:
        raise ValueError("Material label hash differs from the frozen record")
    h, depth = 1000*cfg["cell_m"], 1000*cfg["depth_m"]
    if not np.isfinite([h,depth]).all() or min(h,depth)<=0:
        raise ValueError("Invalid physical scale")
    counts = np.bincount(a.ravel(),minlength=5)[1:]
    if list(counts[:2]) != [cfg["soft_cells"], cfg["mag_cells"]] or not np.allclose(
            counts*h*h*depth,record["volumes_mm3"],rtol=1e-8,atol=1e-8):
        raise ValueError("Physical volumes differ from design record")
    for index, ((x,y),(w,t)) in enumerate(zip(record["module_origins"],cfg["module_wh_cells"],strict=True),3):
        shape = {(j,i) for j in range(y,y+t) for i in range(x,x+w)}
        if shape != set(zip(*np.where(a==index))):
            raise ValueError(f"Module {index} differs from its full rectangle")
    return a,h,depth


def components(mask):
    remaining = set(zip(*np.where(mask)))
    while remaining:
        start = min(remaining)
        remaining.remove(start)
        found, stack = {start}, [start]
        while stack:
            y,x = stack.pop()
            for other in ((y-1,x),(y+1,x),(y,x-1),(y,x+1)):
                if other in remaining:
                    remaining.remove(other)
                    found.add(other)
                    stack.append(other)
        yield found


def surface(cells, pitch, depth):
    vertices, faces, ids = [], [], {}
    def quad(corners):
        indices=[]
        for xyz in corners:
            if xyz not in ids:
                ids[xyz]=len(vertices)
                vertices.append((xyz[0]*pitch,xyz[1]*pitch,xyz[2]*depth))
            indices.append(ids[xyz])
        a,b,c,d = indices
        faces.extend([(a,b,c),(a,c,d)])
    for y,x in sorted(cells):
        ring=[(x,y),(x+1,y),(x+1,y+1),(x,y+1)]
        quad([(*v,1) for v in ring])
        quad([(*v,0) for v in reversed(ring)])
        for i,neighbor in enumerate(((y-1,x),(y,x+1),(y+1,x),(y,x-1))):
            if neighbor not in cells:
                p,q=ring[i],ring[(i+1)%4]
                quad([(*p,0),(*q,0),(*q,1),(*p,1)])
    return np.asarray(vertices,dtype=float),np.asarray(faces,dtype=int)


def mesh_object(model,name,vertices,faces):
    mesh=model.AddMeshObject()
    mesh.SetName(name)
    mesh.SetGeometry([lib3mf.Position(tuple(v)) for v in vertices],
                     [lib3mf.Triangle(tuple(f)) for f in faces])
    if not mesh.IsManifoldAndOriented() or not mesh.IsValid():
        raise ValueError(f"{name}: nonmanifold source geometry; inspect the label contacts")
    return mesh


def write_stl(path,vertices,faces):
    with path.open("wb") as f:
        f.write(b"Crawling V2 nominal mesh | units mm".ljust(80,b" "))
        f.write(struct.pack("<I",len(faces)))
        for tri in vertices[faces]:
            normal=np.cross(tri[1]-tri[0],tri[2]-tri[0])
            normal/=np.linalg.norm(normal)
            f.write(struct.pack("<12fH",*normal,*tri.ravel(),0))


def inspect_file(path,expected):
    model=WRAPPER.CreateModel()
    reader=model.QueryReader(path.suffix[1:])
    reader.SetStrictModeActive(True)
    reader.ReadFromFile(str(path.resolve()))
    if reader.GetWarningCount():
        raise ValueError(f"{path.name}: reader warning {reader.GetWarning(0)}")
    it=model.GetMeshObjects()
    volumes={}
    while it.MoveNext():
        obj=it.GetCurrentMeshObject()
        name=obj.GetName() if path.suffix==".3mf" else path.stem
        if not obj.IsManifoldAndOriented() or not obj.IsValid():
            raise ValueError(f"{path.name}: mesh failed read-back validation")
        v=np.array([p.Coordinates[:] for p in obj.GetVertices()])
        faces=np.array([p.Indices[:] for p in obj.GetTriangleIndices()])
        t=v[faces]
        volume=np.einsum("ij,ij->i",t[:,0],np.cross(t[:,1],t[:,2])).sum()/6
        if name in volumes or name not in expected or not np.isclose(volume,expected[name],atol=1e-5):
            raise ValueError(f"{name}: wrong signed volume {volume}")
        volumes[name]=round(float(volume),6)
    if set(volumes)!=set(expected):
        raise ValueError("Missing parts after reload")
    if path.suffix==".3mf":
        items=model.GetBuildItems()
        if model.GetUnit()!=lib3mf.ModelUnit.MilliMeter or not items.MoveNext():
            raise ValueError("Missing millimeter assembly")
        assembly=model.GetComponentsObjectByID(items.GetCurrent().GetObjectResourceID())
        members=[assembly.GetComponent(i).GetObjectResource().GetName() for i in range(assembly.GetComponentCount())]
        if items.MoveNext() or Counter(members)!=Counter(expected.keys()):
            raise ValueError("Assembly membership changed")
    return volumes


def drawing(path,a,h,depth,record,cfg):
    unit=18
    x0,y0=50,205
    def txt(x,y,s,size=13):
        return f'<text x="{x}" y="{y}" font-family="sans-serif" font-size="{size}">{escape(s)}</text>'
    colors=["white","#369d8f","#b73940","#314769","#987330"]
    lines=['<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 680 340" width="680" height="340">',
           '<rect width="680" height="340" fill="white"/>',
           txt(18,23,"Nominal undeformed section | coordinates in mm",19)]
    for j,i in zip(*np.where(a)):
        v=a[j,i]
        color="#e8872d" if v==2 and i>=a.shape[1]//2 else colors[v]
        lines.append(f'<rect x="{x0+i*unit}" y="{y0-(j+1)*unit}" width="{unit}" height="{unit}" fill="{color}" stroke="#fff" stroke-width=".5"/>')
    for i in range(0,a.shape[1]+1,4):
        x=x0+i*unit
        lines.append(txt(x-3,y0+18,f"{i*h:g}"))
    for j in range(0,a.shape[0]+1,2):
        lines.append(txt(24,y0-j*unit,f"{j*h:g}"))
    lines+=[txt(495,222,"X (forward)"),txt(8,45,"Y"),txt(18,253,f"Grid {h:g} mm | Z extrusion {depth:g} mm | nominal through-pockets"),
            txt(18,276,"Teal: soft    Red: M0 +X    Orange: M0 -X    Blue: battery    Ochre: PCB")]
    for k,(origin,wh) in enumerate(zip(record["module_origins"],cfg["module_wh_cells"])):
        x,y=origin;w,t=wh
        lines.append(txt(18,301+k*20,f"{NAMES[k+3]} pocket: origin ({x*h:g}, {y*h:g}) mm; {w*h:g} x {t*h:g} x {depth:g} mm"))
    path.write_text("\n".join(lines+["</svg>"]),encoding="utf8")


def export(record_path,config_path,parent):
    record=json.loads(record_path.read_text(encoding="utf8"))
    cfg=json.loads(config_path.read_text(encoding="utf8"))
    a,h,depth=validate(record,cfg)
    parent.mkdir(parents=True,exist_ok=True)
    dest=parent/record["design_sha"][:16]
    inputs={"design_sha":record["design_sha"],"cell_mm":h,"depth_mm":depth,
            "origins":record["module_origins"],"module_wh_cells":cfg["module_wh_cells"],
            "exporter_sha256":file_hash(Path(__file__)),"lib3mf":version("lib3mf")}
    if dest.exists():
        prior=json.loads((dest/"manifest.json").read_text(encoding="utf8"))
        if prior["inputs"]!=inputs or any(file_hash(dest/n)!=v for n,v in prior["sha256"].items()):
            raise ValueError("Existing export differs. Choose a separate output parent to retain both versions.")
        return dest
    with TemporaryDirectory(dir=parent) as tmp:
        out=Path(tmp)/"model"
        out.mkdir()
        model=WRAPPER.CreateModel()
        model.SetUnit(lib3mf.ModelUnit.MilliMeter)
        materials=model.AddBaseMaterialGroup()
        assembly=model.AddComponentsObject()
        assembly.SetName("Nominal soft and magnetic assembly")
        ident=WRAPPER.GetIdentityTransform()
        xx=np.indices(a.shape)[1]
        masks={"soft":a==1,"mag_plus_x":(a==2)&(xx<a.shape[1]/2),
               "mag_minus_x":(a==2)&(xx>=a.shape[1]/2)}
        expected={}
        for material,mask in masks.items():
            mid=materials.AddMaterial(material,WRAPPER.RGBAToColor(*COLORS[material],255))
            for i,cells in enumerate(components(mask),1):
                name=f"{material}_{i:02d}"
                v,f=surface(cells,h,depth)
                mesh=mesh_object(model,name,v,f)
                mesh.SetObjectLevelProperty(materials.GetResourceID(),mid)
                assembly.AddComponent(mesh,ident)
                expected[name]=len(cells)*h*h*depth
                path=out/(name+".stl")
                write_stl(path,v,f)
                inspect_file(path,{name:expected[name]})
        model.AddBuildItem(assembly,ident)
        path=out/"materials.3mf"
        model.QueryWriter("3mf").WriteToFile(str(path.resolve()))
        parts=inspect_file(path,expected)
        cells=set(zip(*np.where((a==1)|(a==2))))
        v,f=surface(cells,h,depth)
        check=out/"body_fit.stl"
        write_stl(check,v,f)
        inspect_file(check,{"body_fit":len(cells)*h*h*depth})
        drawing(out/"layout.svg",a,h,depth,record,cfg)
        manifest={"inputs":inputs,"source_record":record_path.name,"source_record_sha256":file_hash(record_path),
                  "source_config_sha256":file_hash(config_path),"units":"mm","size_mm":np.ptp(v,axis=0).tolist(),
                  "parts_mm3":parts,"body_mm3":sum(parts.values()),"pocket_volumes_mm3":record["volumes_mm3"][2:],
                  "sha256":{p.name:file_hash(p) for p in sorted(out.iterdir())}}
        (out/"manifest.json").write_text(json.dumps(manifest,indent=2),encoding="utf8")
        out.rename(dest)
    return dest


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("record",type=Path)
    parser.add_argument("--config",type=Path,required=True)
    parser.add_argument("--out",type=Path,default=Path(__file__).resolve().parents[1]/"fabrication"/"exports")
    args=parser.parse_args()
    print(export(args.record,args.config,args.out))
