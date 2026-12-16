"""Audit the contact force on saved Q1 robot boundaries without a new solve.

Run python contact_check.py beside the completed results/ and results/raw/.
The two diagnostic CSVs do not alter the controller, scores or archive.
Each robot gets one row, including interrupted slots with blank observables.

A material bottom chord has constant reference arc Jacobian, and Q1 gives
a linear current gap along it. Use signed depth d = -gap in metres,
p = k max(d,0)^2 / (max(d,0)+e) in Pa. A primitive of p/k is
H(d) = a^2/2 - e a + e^2 log(1+a/e), a=max(d,0), e=1e-6 m.
Its exact average over a chord, [H(d1)-H(d0)]/(d1-d0), divides by the
SIGNED difference of the unclipped depths. Use the midpoint limit for
nearly constant depth. Multiply by k, reference chord length and 3 mm
width to get N. This checks the exported spatial integral only. It cannot
reconstruct in-step contact events or certify the weak-form quadrature.

The frozen support check uses trapezoidal impulses over consecutive saved
samples, normalized by total impulse. Check also a 4 ms alternative by
summing fine impulses, retaining all samples within each wider bin. This
is a sensitivity diagnostic, not an additional score or a time-step solve.
The original no-support criterion concerns a complete interval, so a
single frame under 10^-4 weight is recorded separately. Time is absolute
seconds from the initial state, gap positive above the floor in micrometres.
"""
from pathlib import Path
import csv
import hashlib
import json

import numpy as np


RESULTS = Path(__file__).resolve().parent / "results"
EPS = 1e-6
ZERO = 1e-4
BASE_CHECKS = {"repeat", "half", "mesh", "long"}
EVENT_FIELDS = ["id", "phase", "group", "env", "status", "frame", "t_s",
                "min_floor_gap_um", "native_over_weight", "analytic_over_weight",
                "prev_native_over_weight", "next_native_over_weight",
                "prev_interval_over_weight", "next_interval_over_weight"]


def require(cond, msg):
    if not cond:
        raise ValueError(msg)


def primitive(d):
    a = np.maximum(d, 0.)
    return .5*a**2 - EPS*a + EPS**2*np.log1p(a/EPS)


def line_integral(xy_m, k):
    ref = xy_m[0]
    length = np.linalg.norm(np.diff(ref, axis=0), axis=1)
    x = ref[:, 0]
    require((np.diff(x) > 0).all() and np.any(np.abs(x-.012) < 1e-12),
            "Expected monotone floor edges split exactly at 12 mm")
    front = (x[1:]+x[:-1])*.5 >= .012
    depth = -xy_m[:, :, 1]
    span = np.diff(depth, axis=1)
    mid = np.maximum((depth[:, :-1]+depth[:, 1:])*.5, 0.)
    avg = np.divide(np.diff(primitive(depth), axis=1), span, out=mid**2/(mid+EPS),
                    where=np.abs(span) > 1e-13)
    force = .003*length*k*avg
    return np.column_stack([force[:, ~front].sum(1), force[:, front].sum(1)])


def support(force, weight, fpc, dt, bins=1):
    """Integrate grouped impulses without dropping intermediate force samples."""
    require(fpc % bins == 0, "bins cross cycle boundaries")
    impulses = .5*dt*(force[1:]+force[:-1]).reshape(-1, bins, 2).sum(1)
    total = impulses.sum(1)
    zero = total < ZERO*weight*dt*bins
    front = np.divide(impulses[:, 1], total, out=np.full_like(total, .5), where=~zero)
    front = front.reshape(-1, fpc//bins)
    lo, hi = front.min(1), front.max(1)
    return lo, hi, (lo < .4) & (hi > .6), total/(weight*dt*bins)


def events(info, t, gaps, force, analytic, intervals, start):
    for j in np.flatnonzero((force < ZERO) | (analytic < ZERO)):
        yield dict(**info, frame=int(j+start), t_s=t[j], min_floor_gap_um=1e6*gaps[j],
                   native_over_weight=force[j], analytic_over_weight=analytic[j],
                   prev_native_over_weight=force[j-1] if j else None,
                   next_native_over_weight=force[j+1] if j+1 < len(t) else None,
                   prev_interval_over_weight=intervals[j-1] if j else None,
                   next_interval_over_weight=intervals[j] if j < len(intervals) else None)


def check(row):
    name = row["id"]
    base = dict(id=name, phase=row["phase"], group=row["group"], env=row["env_id"],
                status=row["status"])
    diag = dict(**base, section="audit" if name in BASE_CHECKS else row["phase"])
    if "raw" not in row:
        require(row["S"] is None and row["Q"] is None, "missing scored state "+name)
        return diag, []
    path = RESULTS.parent/row["raw"]
    require(hashlib.sha256(path.read_bytes()).hexdigest() == row["raw_sha256"], "hash "+name)
    with np.load(path, allow_pickle=False) as z:
        fpc = int(z["fpc"])
        start = 4*fpc
        t = z["t"][start:]
        native = z["normal"][start:]
        floor = z["xy"][:, z["bottom"]]*.001
    dt = row["period"]/fpc
    weight = row["mass_mg"]*9.81e-6
    bins = round(.004/dt)
    require(abs(dt*bins-.004) < 1e-12 and np.allclose(np.diff(t), dt, rtol=0, atol=1e-12)
            and len(t) == row["cycles"]*fpc+1, "time grid "+name)
    exact = line_integral(floor, row["kn"])[start:]
    lo, hi, switches, ratio = support(native, weight, fpc, dt)
    elo, ehi, eswitch, eratio = support(exact, weight, fpc, dt)
    wlo, whi, wswitch, _ = support(native, weight, fpc, dt, bins)
    require(np.allclose(lo, row["front_min"], rtol=0, atol=1e-12)
            and np.allclose(hi, row["front_max"], rtol=0, atol=1e-12)
            and switches.sum() == row["support_cycles"]
            and np.sum(ratio < ZERO) == row["flight_intervals"], "ledger "+name)
    nf = native.sum(1)/weight
    ef = exact.sum(1)/weight
    gap = floor[start:, :, 1].min(1)
    details = list(events(base, t, gap, nf, ef, ratio, start))
    diag.update(cycles=row["cycles"], native_interval_ms=dt*1000,
                native_zero_frames=int((nf < ZERO).sum()), analytic_zero_frames=int((ef < ZERO).sum()),
                native_zero_intervals=int((ratio < ZERO).sum()),
                analytic_zero_intervals=int((eratio < ZERO).sum()),
                min_native_frame_over_weight=nf.min(), min_analytic_frame_over_weight=ef.min(),
                min_native_interval_over_weight=ratio.min(), min_analytic_interval_over_weight=eratio.min(),
                max_half_force_diff_over_weight=np.max(np.abs(native-exact))/weight,
                max_front_extreme_diff=max(np.abs(elo-lo).max(), np.abs(ehi-hi).max()),
                native_max_cycle_low=lo.max(), native_min_cycle_high=hi.min(),
                analytic_max_cycle_low=elo.max(), analytic_min_cycle_high=ehi.min(),
                merged4ms_max_cycle_low=wlo.max(), merged4ms_min_cycle_high=whi.min(),
                native_switches=int(switches.sum()), analytic_switches=int(eswitch.sum()),
                merged4ms_switches=int(wswitch.sum()),
                changed_cycles_analytic=int(np.count_nonzero(eswitch != switches)),
                changed_cycles_merged4ms=int(np.count_nonzero(wswitch != switches)))
    return diag, details


def write(name, rows, columns):
    with (RESULTS/name).open("w", encoding="utf8", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=columns, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def main():
    entries, incidents = [], []
    for line in (RESULTS/"evaluations.jsonl").read_text("utf8").splitlines():
        row = json.loads(line)
        if row.get("mode", "robot") == "robot":
            diag, details = check(row)
            entries.append(diag)
            incidents.extend(details)
    valid = [r for r in entries if "cycles" in r]
    require(valid, "No archived robot states")
    write("contact_check.csv", entries, valid[0].keys())
    write("contact_zero_frames.csv", incidents, EVENT_FIELDS)
    print(len(entries), "robot rows,", len(valid), "with trajectories,", len(incidents), "flagged frames")
    for section in ("train", "review", "audit", "extra", "preflight"):
        rows = [r for r in valid if r["section"] == section]
        print(section, len(rows), "runs",
              sum(r["cycles"] for r in rows), "cycles, changes from analytic pressure:",
              sum(r["changed_cycles_analytic"] for r in rows), "from 4 ms grouping:",
              sum(r["changed_cycles_merged4ms"] for r in rows))
    review = [r for r in valid if r["section"] == "review"]
    for field in ("max_half_force_diff_over_weight", "max_front_extreme_diff", "native_max_cycle_low"):
        print("max review", field, max((r[field],r["id"]) for r in review))
    print("review changes at 4 ms", [(r["id"],r["changed_cycles_merged4ms"]) for r in review
                                    if r["changed_cycles_merged4ms"]])


if __name__ == "__main__":
    main()
