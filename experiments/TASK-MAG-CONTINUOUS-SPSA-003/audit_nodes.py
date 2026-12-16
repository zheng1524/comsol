"""Read-only re-integration of saved COMSOL robot states.

Run python audit_nodes.py results zero off free half pre_plus pre_minus
The CSV's pass/fail concerns reproduction of exported spatial integrals ONLY.
The signed impulse residuals use sampled forces, not internal solver stages.
These diagnostics cannot certify time convergence or gait.
"""
import argparse
import csv
import json
from pathlib import Path

import numpy as np
from numpy.polynomial.legendre import leggauss


def node_mass(x, cells, kind):
    """Q1 consistent mass row sums (mg), 2×2 Gauss on the reference mesh in mm."""
    density = np.array([0., 1.05, 1.55, 2.35, 1.80])  # mg/mm³
    if not np.all(np.isin(kind, [1, 2, 3, 4])):
        raise ValueError("unknown material")
    weights = np.zeros(len(x))
    gauss = (leggauss(2)[0]+1)/2  # map to [0,1]², each weight 1/4
    for u in gauss:
        for v in gauss:
            shape = np.array([(1-u)*(1-v), u*(1-v), u*v, (1-u)*v])
            grad = np.array([[v-1, 1-v, v, -v], [u-1, -u, u, 1-u]])
            jac = np.linalg.det(grad @ x[cells])
            if np.any(jac <= 0):
                raise ValueError("nonpositive reference Jacobian")
            dm = .25 * jac * 3 * density[kind]
            np.add.at(weights, cells, dm[:, None]*shape)
    return weights


def normal_force(xy, bottom, kn):
    """Integrate floor pressure independently on each half, in N.

    Use 3 Gauss points per reference chord to reproduce the COMSOL IntLine
    export. This need not be the same rule as weak-form assembly.
    """
    ref = xy[0, bottom]
    length = np.linalg.norm(np.diff(ref, axis=0), axis=1) * .001
    gap = xy[:, bottom, 1] * .001
    forces = np.zeros((len(gap), 2))
    for s, weight in zip(*leggauss(3)):
        d = np.maximum(0., -((1-s)*gap[:, :-1]+(1+s)*gap[:, 1:])/2)
        pressure = kn*d**2/(d+1e-6)
        right = ((1-s)*ref[:-1, 0]+(1+s)*ref[1:, 0])/2 >= 12.
        force = pressure * length * .003 * weight/2
        forces[:, 0] += force[:, ~right].sum(axis=1)
        forces[:, 1] += force[:, right].sum(axis=1)
    return forces


def audit(path, kn):
    with np.load(path, allow_pickle=False) as f:
        xy, data = f["xy"], f["data"]
        t, fpc = f["t"], int(f["fpc"])
        weights = node_mass(xy[0], f["cells"], f["kind"])
        normal = normal_force(xy, f["bottom"], kn)
    mass = weights.sum()
    mg = mass * 1e-6 * 9.81
    com = np.einsum("i,tij->tj", weights, xy) / mass
    mass_error = np.max(abs(data[:, 1]*3000 - mass))
    com_error = np.max(abs(com - 1000*data[:, 2:4]/data[:, 1:2]))
    normal_error = np.max(abs(normal - .003*data[:, 23:25])) / mg
    # Absolute tolerances allow for the float32 nodal displacements in the log.
    ok = mass_error < 1e-6 and com_error < 1e-6 and normal_error < 1e-5

    i = 4*fpc
    dt = t[-1] - t[i]
    external = .003*np.column_stack([data[:, 25], data[:, 23]+data[:, 24]])
    external[:, 1] -= mg
    impulse = np.trapezoid(external[i:], t[i:], axis=0)
    dp = .003*(data[-1, 4:6]-data[i, 4:6])
    residual = impulse - dp
    travel = np.trapezoid(1000*data[i:, 4]/data[i:, 1], t[i:])
    return dict(id=path.stem, frames_per_cycle=fpc, kn_N_m3=kn, mass_mg=mass,
                max_mass_error_mg=mass_error, max_com_error_mm=com_error,
                max_half_normal_error_over_weight=normal_error,
                spatial_integrals="pass" if ok else "fail",
                nodal_dx_mm=com[-1, 0]-com[i, 0], sampled_integral_vx_mm=travel,
                score_duration_s=dt, sampled_rx_Ns=residual[0], sampled_ry_Ns=residual[1],
                sampled_rx_over_weight_duration=residual[0]/(mg*dt),
                sampled_ry_over_weight_duration=residual[1]/(mg*dt))


def contact_settings(root, ids):
    """Use actual per-run stiffness, including penalty sensitivity runs."""
    settings = {}

    def collect(records):
        for r in records:
            if r["id"] in ids and r.get("mode", "robot") == "robot" and "kn" in r:
                if settings.setdefault(r["id"], r["kn"]) != r["kn"]:
                    raise ValueError("conflicting contact settings for "+r["id"])

    ledger = root/"evaluations.jsonl"
    if ledger.exists():
        with ledger.open(encoding="utf-8-sig") as fp:
            collect(json.loads(line) for line in fp if line.strip())
    if not set(ids) <= settings.keys():
        for config in (root.parent/"local").glob("*/input.json"):
            collect(json.loads(config.read_text(encoding="utf-8-sig")))
    missing = set(ids)-settings.keys()
    if missing:
        raise ValueError(f"robot contact metadata missing for {sorted(missing)}")
    return settings


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("results", type=Path)
    parser.add_argument("ids", nargs="+")
    args = parser.parse_args()
    knobs = contact_settings(args.results, args.ids)
    rows = [audit(args.results/"raw"/(key+".npz"), knobs[key]) for key in args.ids]
    with (args.results/"node_audit.csv").open("w", newline="", encoding="utf-8") as fp:
        writer = csv.DictWriter(fp, fieldnames=rows[0].keys())
        writer.writeheader()
        writer.writerows(rows)
    if any(row["spatial_integrals"] != "pass" for row in rows):
        raise SystemExit("spatial integral mismatch, see node_audit.csv")
