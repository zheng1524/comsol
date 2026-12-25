"""Raw observations for MAG-014 V2. No plans, labels, fit, solver or network.
SI conversions are unnecessary here: MAG-013 uses millimetres and milliseconds.
"""
from pathlib import Path
import numpy as np
import hashlib
import json

ROOT = Path(__file__).resolve().parents[1] / "MAG-013"
CASES = ("3163_019", "3163_019_A", "3163_037")

def read(path):
    return json.loads(Path(path).read_text(encoding="utf-8-sig"))

def digest_fields(material):
    return [hashlib.sha256(np.ascontiguousarray(a, dtype="<f8").tobytes()).hexdigest()
            for a in material]

def actual(tag, root=ROOT):
    """Return uncompressed material fields, fixed hardware / magnet angles and configuration."""
    origin = Path(root) / "next_start" / tag
    meta = read(origin / "manifest.json")
    with np.load(origin / "material.npz", allow_pickle=False) as f:
        material = f["a"]
    if meta["id"] != tag or digest_fields(material) != meta["hashes"]:
        raise ValueError("Restart hash mismatch: " + tag)
    return material, meta["rigid"], read(origin / "physics.json")

def local_mask(patch, mass, cfg, pcb):
    """Same centre and support test as MAG-013 shape.patch_mask."""
    p = np.asarray(patch, dtype=np.float64).reshape(4,40,17,4)
    weight = (np.sum(mass)+sum(cfg["rigid_mg"]))*0.00981
    test = p.sum((2,3)) >= 0.01*weight
    part = (p*test[:,:,None,None]).sum(1)
    shares = part / np.maximum(part.sum((1,2)),1.e-10)[:,None,None]
    mask = shares[-2:].min(0) >= cfg["patch_min_fraction"]
    xx,zz = np.linspace(0,100,35)[1::2,None],np.arange(-9,12,6)[None,:]
    return mask & ~((abs(xx-pcb[0])<4.5)&(abs(zz-pcb[2])<5.5))

def load_input(tag, root=ROOT):
    """Read a parent, without imposing feature types, phase windows or fitting labels.
    161 states bound 160 scored intervals. The common translation has been
    removed from positions. Local slip is still in the lab frame.
    'chosen' is the existing geometry actuator mask, not a learned feature.
    """
    fields, rigid, cfg = actual(tag, root)
    with np.load(Path(root)/"study"/"tracks"/(tag+".npz"), allow_pickle=False) as obs:
        st=slice(160,321)
        iv=slice(160,320)
        cm=obs["cm"][st]
        rigid_states=obs["R"][st]
        # u is quantized to micrometres. Use float before any subtraction.
        position=obs["x0"][None,:,:] + 0.001*obs["u"][st].astype(np.float64)
        signals=dict(
            t_over_T=np.arange(160,321)/cfg["frames_per_cycle"],
            node_xyz_relative_mm=position-cm[:,None,:],
            rigid_xyz_relative_mm=rigid_states[:,:,0,:]-cm[:,None,:],
            rigid_rotation=rigid_states[:,:,3:6,:],
            node_normal_load=obs["pressure"][iv].astype(np.float64),
            patch=obs["patch"][iv],
            slip_load=obs["slip_load"][iv],
            support_ratio=obs["ratio"][iv],
            reference_nodes_mm=obs["x0"],
            node_mass_mg=obs["mass"],
            body_grid_n=obs["n"],
            node_ids=obs["ids"])
    mask=local_mask(signals["patch"],signals["node_mass_mg"],cfg,rigid["Q"][1])
    return dict(material=fields, rigid=rigid, chosen=mask, signals=signals)
