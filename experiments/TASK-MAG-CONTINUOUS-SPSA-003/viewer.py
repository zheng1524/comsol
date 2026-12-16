"""Standalone playback of real solver output. No fitted kinematics or interpolation."""
from pathlib import Path
import numpy as np
import base64,json,sys
from solve import HERE
from spsa import scenarios
from pilot import load

def outline(cells):
    edges=set()
    for q in cells:
        for a,b in zip(q,np.roll(q,-1)):
            if (b,a) in edges:edges.remove((b,a))
            else:edges.add((a,b))
    nxt=dict(edges)
    if len(nxt)!=len(edges):raise ValueError("branched contour")
    i=min(nxt);seq=[i]
    while nxt:
        i=nxt.pop(i)
        if i==seq[0]:break
        seq.append(i)
    if nxt or i!=seq[0]:raise ValueError("multiple contours")
    return seq

def pack(r):
    s=dict(name=r["id"],S=r["S"],status=r["status"],steps=r.get("steps_mm"))
    if "raw" not in r:return s
    with np.load(HERE/r["raw"]) as z:
        q,k=z["cells"],z["kind"]
        polys=[outline(q)]+[outline(q[k==v]) for v in [2,3,4]]
        ids=np.unique(np.concatenate(polys))
        s["paths"]=[np.searchsorted(ids,p).tolist() for p in polys]
        f=int(z["fpc"]);assert f==60
        ix=slice(4*f,None)
        xy=z["xy"][ix][:,ids]
        assert xy.shape[0]==241 and abs(xy).max()<32.76
        quant=np.rint(xy*1000).astype("<i2")
        assert np.max(np.abs(quant*.001-xy))<=.000500001
        s["xy"]=base64.b64encode(quant.tobytes()).decode()
        s["nv"]=len(ids)
        s["bounds"]=[float(xy[...,0].min()),float(xy[...,0].max()),float(xy[...,1].max())]
        c=z["com"][ix]
        s["com"]=np.round(c,6).tolist();s["dx"]=np.round(c[:,0]-c[0,0],6).tolist()
        n=z["normal"][4*f:]
        imp=(n[:-1]+n[1:])*.5
        y=np.divide(100*imp[:,1],imp.sum(axis=1),out=np.full(4*f,-1.),where=imp.sum(axis=1)>=1.e-4*r['mass_mg']*9.81e-6)
        assert np.allclose(y.reshape(4,f).min(1),100*np.array(r['front_min']))
        assert np.allclose(y.reshape(4,f).max(1),100*np.array(r['front_max']))
        s["support"]=[None]+[None if v<0 else round(float(v),2) for v in y]
    return s

def main(preview=False):
    out=HERE/"results"
    db={r["id"]:r for r in map(json.loads,(out/"evaluations.jsonl").read_text(encoding="utf8").splitlines())}
    env=scenarios()["common"]|scenarios()["holdout"]
    groups=["B","A","F","D","N"]
    if preview:
        runs=dict(nominal={"B":pack(db["zero"]),"U":pack(db["updated"])})
    else:
        runs={e:{g:pack(db[g+"_"+e]) for g in groups} for e in env}
    doc=(HERE/"viewer.in").read_text("utf8").replace("@DATA@",json.dumps(dict(env=env,runs=runs),
                           ensure_ascii=False,allow_nan=False,separators=(",",":")))
    path=HERE/("local/preview.html" if preview else "results/replay.html")
    path.write_text(doc,encoding="utf8",newline="\n")
    print(path,path.stat().st_size)

if __name__=="__main__":main("--preview" in sys.argv)
