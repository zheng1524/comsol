"""Decode hierarchical coefficients on the fixed reference material lattice."""
import hashlib
import json
from pathlib import Path

import numpy as np
from scipy import ndimage

ROOT = Path(__file__).resolve().parent
CFG = json.loads((ROOT / "config.json").read_text())
SEED = np.array([0.15,-0.1,0.08,-0.22,0.17,-0.1,0,0,0,0.])


def field(q, split_x, split_y):
    base = np.r_[q, -np.sum(q)].reshape(2,2)
    a = np.repeat(base, 2, axis=1)
    a += np.repeat(split_x.reshape(2,2), 2, axis=1) * [1,-1,1,-1]
    fine = np.repeat(a, 2, axis=0)
    fine += np.repeat(split_y.reshape(2,4), 2, axis=0) * np.array([1,-1,1,-1])[:,None]
    y,x = np.indices((CFG["ny"], CFG["nx"]))
    return ndimage.gaussian_filter(fine[4*y//CFG["ny"],4*x//CFG["nx"]],CFG["smoothing_cells"],mode="nearest")


def decode(params):
    if len(params) not in (10,18,34):
        raise ValueError("expected 10, 18 or 34 coordinates")
    p = np.pad(params,(0,34-len(params)))
    y,x = np.indices((CFG["ny"],CFG["nx"]))
    # A smooth arched seed bias is shared by every search strategy.
    arch = 1.6 + 2.3*np.sin(np.pi*(x+0.5)/CFG["nx"])
    occupancy = -0.28*abs(y+0.5-arch) + field(p[:3],p[10:14],p[18:26])
    magnetic = 0.13*np.cos(2*np.pi*(x+0.5)/CFG["nx"]) + 0.06*y + field(p[3:6],p[14:18],p[26:34])
    labels = np.zeros_like(x,dtype=np.uint8)
    origins = np.array(CFG["module_origins"])+np.rint(p[6:10].reshape(2,2)*CFG["layout_travel_cells"]).astype(int)
    for i,((ox,oy),(w,h)) in enumerate(zip(origins,CFG["module_wh_cells"])):
        box = labels[oy:oy+h,ox:ox+w]
        if box.size!=w*h or np.any(box):
            return labels,origins,"module_overlap_or_bounds"
        box[:] = 3+i
    modules = labels>=3
    coat = ndimage.binary_dilation(modules,structure=np.ones((3,3))) & ~modules
    labels[coat] = 1
    n = CFG["soft_cells"]+CFG["mag_cells"]-coat.sum()
    def top(scores,mask,count):
        ids = np.flatnonzero(mask)
        return ids[np.argsort(-scores.ravel()[ids],kind="stable")[:count]]
    occupied = top(occupancy,labels==0,n)
    labels.flat[occupied]=1
    labels.flat[top(magnetic,(labels==1)&~coat,CFG["mag_cells"])]=2
    mask=labels>0
    if ndimage.label(mask)[1]!=1:
        return labels,origins,"disconnected"
    # All occupied cells must belong to connected overlapping 2x2 squares.
    squares=mask[:-1,:-1]&mask[1:,:-1]&mask[:-1,1:]&mask[1:,1:]
    cover=np.zeros_like(mask)
    for j in (0,1):
        for i in (0,1):
            cover[j:j+squares.shape[0],i:i+squares.shape[1]] |= squares
    if not np.array_equal(cover,mask) or ndimage.label(squares)[1]!=1:
        return labels,origins,"sub_2cell_feature"
    return labels,origins,"ok"


def digest(labels):
    return hashlib.sha256(labels.tobytes()).hexdigest()

