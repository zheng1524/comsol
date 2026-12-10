"""Independently check 3MF placement and cross-check actual Slic3r STL sections."""
import argparse
from collections import Counter
import json
import os
from pathlib import Path
import struct
import subprocess
from tempfile import TemporaryDirectory
from xml.etree import ElementTree as ET
from zipfile import ZipFile

import numpy as np
from print_geometry import components, file_hash, validate

SLIC3R="{http://slic3r.org/namespaces/slic3r}"


def oriented_face(points):
    return min(tuple(points[i:]+points[:i]) for i in range(3))


def verify_package(folder,expected):
    with ZipFile(folder/"materials.3mf") as archive:
        root=ET.fromstring(archive.read("3D/3dmodel.model"))
    nodes={node.attrib["id"]:node for node in root.findall("{*}resources/{*}object")}
    build=root.findall("{*}build/{*}item")
    if root.get("unit","millimeter")!="millimeter" or len(build)!=1:
        raise ValueError("Invalid 3MF scale or build")
    parts=nodes[build[0].attrib["objectid"]].findall("{*}components/{*}component")
    names=[]
    for link in [*build,*parts]:
        if "transform" in link.attrib and list(map(float,link.get("transform").split()))!=[1,0,0,0,1,0,0,0,1,0,0,0]:
            raise ValueError("Assembly coordinate transform mismatch")
    for ref in parts:
        obj=nodes[ref.attrib["objectid"]]
        name=obj.attrib["name"]
        names.append(name)
        v=[tuple(float(p.get(k)) for k in "xyz") for p in obj.findall(".//{*}vertex")]
        pack=Counter(oriented_face([v[int(t.get(k))] for k in ("v1","v2","v3")]) for t in obj.findall(".//{*}triangle"))
        data=(folder/(name+".stl")).read_bytes()
        faces=Counter()
        for tri in struct.iter_unpack("<12fH",data[84:]):
            faces[oriented_face([tri[3:6],tri[6:9],tri[9:12]])]+=1
        if pack!=faces:
            raise ValueError(f"{name}: STL and assembled 3MF coordinates differ")
    if Counter(names)!=Counter(expected.keys()):
        raise ValueError("Unexpected component list")


def area(poly):
    return abs(sum(x0*y1-x1*y0 for (x0,y0),(x1,y1) in zip(poly,poly[1:]+poly[:1])))/2


def inside(x,y,poly):
    crossings=0
    for (ax,ay),(bx,by) in zip(poly,poly[1:]+poly[:1]):
        if (ay>y)!=(by>y) and x<ax+(y-ay)*(bx-ax)/(by-ay):
            crossings+=1
    return crossings%2


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("record",type=Path)
    p.add_argument("--config",required=True,type=Path)
    p.add_argument("--model",required=True,type=Path)
    p.add_argument("--slicer",required=True,type=Path)
    p.add_argument("--report",required=True,type=Path)
    args=p.parse_args()
    record=json.loads(args.record.read_text(encoding="utf8"))
    a,h,depth=validate(record,json.loads(args.config.read_text(encoding="utf8")))
    m=json.loads((args.model/"manifest.json").read_text(encoding="utf8"))
    if m["inputs"]["design_sha"]!=record["design_sha"] or any(
            file_hash(args.model/n)!=v for n,v in m["sha256"].items()):
        raise ValueError("Source or export checksum mismatch")
    x=np.indices(a.shape)[1]
    expected={}
    for name,mask in (("soft",a==1),("mag_plus_x",(a==2)&(x<a.shape[1]/2)),
                      ("mag_minus_x",(a==2)&(x>=a.shape[1]/2))):
        for i,cells in enumerate(components(mask),1):
            expected[f"{name}_{i:02d}"]=cells
    verify_package(args.model,expected)
    expected["body_fit"]=set(zip(*np.where((a==1)|(a==2))))
    env={**os.environ,"LC_ALL":"C","LANG":"C","LC_CTYPE":"C"}
    result={"design_sha":record["design_sha"],"slicer_version":subprocess.check_output(
        [str(args.slicer),"--version"],env=env,text=True).strip(),"layer_mm":0.2,
        "3mf_triangles_match_placed_stls":True,"stls":{}}
    with TemporaryDirectory() as temp:
        def slice_file(source,output):
            return subprocess.run([str(args.slicer),"--export-svg","--dont-arrange","--layer-height","0.2",
                "--first-layer-height","0.2","--output",str(output),str(source.resolve())],cwd=temp,
                env=env,capture_output=True,timeout=60)
        for name,cells in expected.items():
            svg=Path(temp)/(name+".svg")
            run=slice_file(args.model/(name+".stl"),svg)
            if run.returncode or not svg.is_file():
                raise ValueError(f"{name}: no slice output")
            layers=ET.parse(svg).getroot().findall("{*}g")
            if len(layers)!=round(depth/0.2):
                raise ValueError("Layer count mismatch")
            x0=min(i for j,i in cells)
            y0=min(j for j,i in cells)
            for layer in layers:
                shapes=[]
                for poly in layer.findall("{*}polygon"):
                    points=[tuple(map(float,p.split(","))) for p in poly.attrib["points"].split()]
                    kind=poly.get(SLIC3R+"type")
                    sign={"contour":1,"hole":-1}[kind]
                    shapes.append((sign,points))
                section=sum(sign*area(poly) for sign,poly in shapes)
                if not np.isclose(section,len(cells)*h*h,atol=1e-5):
                    raise ValueError(f"{name}: wrong slice area {section}")
                for j,i in np.ndindex(a.shape):
                    px,py=(i+0.5-x0)*h,(j+0.5-y0)*h
                    if sum(sign*inside(px,py,poly) for sign,poly in shapes)!=int((j,i) in cells):
                        raise ValueError(f"{name}: wrong label at {j},{i}")
            result["stls"][name]={"layers":len(layers),"area_mm2_each":len(cells)*h*h,
                                  "matched_source_cells_each_layer":True}
        # Some older slicers return success on stderr even if no 3MF polygons were produced.
        probe=Path(temp)/"direct.svg"
        run=slice_file(args.model/"materials.3mf",probe)
        result["direct_3mf_produced_slices"]=bool(run.returncode==0 and probe.exists() and
                                                  ET.parse(probe).getroot().find(".//{*}polygon") is not None)
    args.report.parent.mkdir(parents=True,exist_ok=True)
    args.report.write_text(json.dumps(result,indent=2)+"\n",encoding="utf8")
    print(json.dumps(result))


if __name__=="__main__":
    main()
