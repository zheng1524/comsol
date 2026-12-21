"""Compact loss-bounded replay. All scalar metrics retain original precision."""
import numpy as np
from geometry import OUT

def pack(tag):
    src = OUT/"tracks"/(tag+".npz")
    dst = OUT/"motion"/src.name
    if dst.exists() or not src.exists():
        return
    with np.load(src) as f:
        d = dict(f)
    x = d.pop("xy").astype(float)
    d["x0"] = x[0]
    dx = np.diff(np.rint((x-x[0])*1000),axis=0)
    assert np.max(abs(dx))<32767
    d["dx_um"] = dx.astype("i2")
    dst.parent.mkdir(exist_ok=True,parents=True)
    np.savez_compressed(dst,**d)
    assert abs(load(tag)["xy"]-x).max()<=.0005001

def load(tag):
    pack(tag)
    with np.load(OUT/"motion"/(tag+".npz")) as f:
        d = dict(f)
    d["xy"] = d["x0"]+np.concatenate([np.zeros_like(d["x0"])[None],
                                     d.pop("dx_um").cumsum(0)/1000])
    return d

if __name__=="__main__":
    for p in (OUT/"tracks").glob("*.npz"):
        pack(p.stem)
