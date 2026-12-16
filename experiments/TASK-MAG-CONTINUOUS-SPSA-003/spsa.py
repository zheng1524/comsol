"""Deterministic paired SPSA. No simulation, objective or cache lives here.

replay consumes only previous pairs of raw Q scores (+ then -), in order.
Use None for missing / invalid scores. Never feed review results into replay.
For each proposal evaluate both endpoints under its single xi, independently.
"""
import hashlib
import itertools
import json
import math
from pathlib import Path
import statistics as stats

COORDS = ["m1", "h1", "t0", "t1", "b", "p", "m2", "h2", "t2"]
FULL = list(range(len(COORDS)))
COARSE = FULL[:6]
MANIFEST = Path(__file__).with_name("scenarios.json")
MAX_HALVINGS = 8


def _key(*items):
    return hashlib.sha256("|".join(map(str, items)).encode("ascii")).digest()


def _audit(signs):
    """Signed cosines for suspicious columns, without centering Rademacher bits."""
    flags = []
    if signs:
        for i, j in itertools.combinations(FULL, 2):
            dot = sum(s[i] * s[j] for s in signs)
            if 3 * abs(dot) >= 2 * len(signs):
                flags.append([i, j, dot / len(signs)])
    return flags


def _training(seed):
    # Independent Latin hypercube designs per 12-round block. No joint fit or
    # correlation imposed. The keyed signs do not depend on the sampling stream.
    rows = []
    for block in range(2):
        columns = []
        for j, (lo, hi) in enumerate(((.2, .5), (.85, 1.15), (.85, 1.15), (.9, 1.1))):
            bins = sorted(range(12), key=lambda k: _key("order", seed, block, j, k))
            jitter = [int.from_bytes(_key("jitter", seed, block, j, k)[:6], "big") / 2**48
                      for k in range(12)]
            columns.append([round(lo + (hi-lo) * (b+x) / 12, 12)
                            for b, x in zip(bins, jitter)])
        for xi in zip(*columns):
            t = len(rows) + 1
            signs = [1 if _key("sign", seed, t, i)[0] & 1 else -1 for i in FULL]
            rows.append(dict(t=t, env_id=f"T{seed}-{t:02d}", xi=list(xi), signs=signs))
    return rows


def generate():
    trains = {str(seed): _training(seed) for seed in (23, 41, 71)}
    return dict(version="003.1", coords=COORDS, xi_order=["mu", "Es", "Em", "B"],
                train=trains, common=dict(nominal=[.35, 1, 1, 1], low=[.18, 1, 1, 1],
                                         high=[.55, 1, 1, 1]),
                holdout=dict(H1=[.24, 1.13, .91, .92], H2=[.43, .88, 1.12, 1.07],
                            H3=[.31, 1.05, 1.10, .94]),
                sign_audit={seed: [_audit([r["signs"] for r in rows[i:i+6]])
                                   for i in (2, 14)] for seed, rows in trains.items()})


def scenarios():
    return json.loads(MANIFEST.read_text(encoding="utf-8"))


def _screen(history, opened, floor):
    rows = [r for r in history[-6:] if r["gradient"] is not None]
    flags = _audit([r["delta"] for r in rows])
    n = len(rows)
    med_c = stats.median(r["c"] for r in rows) if rows else None
    eps = max(1e-12, floor/(2*med_c)) if med_c else None
    results = []
    for i in FULL[6:]:
        if i in opened:
            continue
        values = [r["gradient"][i] for r in rows]
        avg = stats.fmean(values) if values else 0.
        sd = stats.stdev(values) if n > 1 else None
        agreement = sum(v*avg > 0 for v in values)
        estimate = 2 * med_c * abs(avg) if med_c else 0.
        reason = []
        if n < 4:
            reason.append("insufficient_pairs")
        if 3 * agreement < 2 * n:
            reason.append("sign_disagreement")
        if estimate <= floor:
            reason.append("weak_signal")
        if any(i in (a, b) and abs(cos) == 1 for a, b, cos in flags):
            reason.append("aliased")
        results.append(dict(i=i, n=n, mean=avg, sd=sd, agreement=agreement, eps=eps,
                            score=abs(avg)/(sd + eps) if sd is not None else None,
                            estimate=estimate, reject=reason))
    # Stable ordering gives ties to the earlier coordinate. Descriptive only.
    chosen = max((item for item in results if not item["reject"]),
                 key=lambda item: item["score"], default=None)
    return chosen, dict(stats=results, sign_audit=flags, median_c=med_c)


def _masks(method, t, history, floor):
    phase = (t - 1) % 12 + 1
    if method == "D" or (method == "F" and t >= 10):
        opened = FULL[:]
    else:
        opened = COARSE + [i for row in history for i in row["released"]]
    active = probe = opened
    action, candidate, evidence = "joint", None, None
    if 3 <= phase <= 8 and method in ("A", "N", "F") and opened != FULL:
        action, probe = "screen", FULL[:]
    elif phase == 9 and method in ("A", "N"):
        best, evidence = _screen(history, opened, floor)
        if best is not None:
            action, candidate = "confirm", best["i"]
            active, probe = [], [candidate]
        else:
            action = "no_candidate"
    return dict(opened=opened, active=active, probe=probe, action=action,
                candidate=candidate, evidence=evidence)


def _radius(t):
    return .08 / t**.101


def _direction(row, masks):
    return [d if i in masks["probe"] else 0 for i, d in enumerate(row["signs"])]


def _shift(z, direction, size):
    return [x + size*d for x, d in zip(z, direction)]


def _pair(z, direction, c, ok):
    plus, minus = _shift(z, direction, c), _shift(z, direction, -c)
    if ok(plus) and ok(minus):
        return plus, minus
    return None, None


def _proposal(method, seed, row, z, history, floor, nominal, ok):
    t = row["t"]
    masks = _masks(method, t, history, floor)
    delta = _direction(row, masks)
    for k in range(MAX_HALVINGS + 1):
        c = _radius(t) / 2**k
        plus, minus = _pair(z, delta, c, ok)
        if plus is not None:
            break
    else:
        c, k = 0., MAX_HALVINGS + 1
    return dict(**masks, method=method, seed=seed, t=t, z=z, plus=plus, minus=minus,
                c=c, c_nominal=_radius(t), rejected_radii=k, delta=delta,
                eta=.04/(1 + (t-1)/5)**.602, xi=nominal if method == "N" else row["xi"],
                env_id="nominal" if method == "N" else row["env_id"])


def _step(row, history, train, floor, ok):
    # Reserve 1/16 of the NEXT symmetric perturbation in its actual direction,
    # and the same box margin on all coordinates. No physical evaluation here.
    t, z = row["t"], row["z"]
    margin = _radius(t+1)/16
    if t < len(train):
        masks = _masks(row["method"], t+1, history + [row], floor)
        direction = _direction(train[t], masks)
    raw = [row["eta"]*g if i in row["active"] else 0.
           for i, g in enumerate(row["gradient"])]
    scale = .10 / max(.10, max(map(abs, raw)))
    for k in range(MAX_HALVINGS + 1):
        trial = _shift(z, raw, scale)
        if (max(map(abs, trial)) <= 1 - margin and ok(trial)
                and (t == len(train) or _pair(trial, direction, margin, ok)[0] is not None)):
            row.update(after=trial, step_scale=scale, rejected_steps=k, reason="updated")
            return
        scale /= 2
    row.update(rejected_steps=MAX_HALVINGS+1, reason="step_infeasible")


def _update(row, pair, history, train, scale, threshold, ok):
    plus, minus = [float(q) if q is not None and math.isfinite(q) else None
                   for q in pair]
    # F follows the fixed schedule even when the ninth comparison is missing.
    fixed = row["method"] == "F" and row["t"] == 9
    row.update(q_plus=plus, q_minus=minus, scale=scale, threshold=threshold,
               gradient=None, weak=None, released=FULL[6:] if fixed else [],
               step_scale=0., rejected_steps=0, after=row["z"])
    if row["plus"] is None:
        if (plus, minus) != (None, None):
            raise ValueError("cannot score a geometrically rejected pair")
        row["reason"] = "geometry_rejected"
    elif plus is None or minus is None:
        row["reason"] = "invalid_pair"
    else:
        diff = plus - minus
        row["weak"] = abs(diff) <= threshold
        row["gradient"] = [diff/scale/(2*row["c"]) * d for d in row["delta"]]
        if row["action"] == "confirm":
            i = row["candidate"]
            avg = next(item["mean"] for item in row["evidence"]["stats"] if item["i"] == i)
            if row["weak"]:
                row["reason"] = "weak_confirmation"
            elif avg * row["gradient"][i] <= 0:
                row["reason"] = "reversed_confirmation"
            else:
                row.update(released=[i], reason="confirmed")
        elif diff == 0:
            row["reason"] = "zero_difference"
        else:
            _step(row, history, train, threshold/scale, ok)


def replay(pairs, scale, threshold, feasible, method="A", seed=23, z0=None, rounds=12):
    """Return center, updates and next proposal. Both scale and threshold are
    in raw Q units. feasible(list_of_9) must be deterministic and geometry-only.
    For rejected proposals record (None,None) to spend that pair's quota.
    """
    data = scenarios()
    train = data["train"][str(seed)]
    if method not in ("A", "F", "D", "N", "C") or not (0 <= len(pairs) <= rounds <= len(train)):
        raise ValueError("unknown method or invalid budget")
    if not (math.isfinite(scale) and scale > 0 and math.isfinite(threshold) and threshold >= 0):
        raise ValueError("expected a positive Q scale and nonnegative threshold")

    def ok(x):
        return all(abs(v) <= 1 for v in x) and bool(feasible(x))

    z = list(map(float, z0)) if z0 is not None else [0.] * 9
    if len(z) == 6:
        z.extend([0.] * 3)
    if len(z) != 9 or any(z[6:]) or not ok(z):
        raise ValueError("expected a feasible coarse seed with second order coefficients zero")
    history = []
    for row in train[:rounds]:
        step = _proposal(method, seed, row, z, history, threshold/scale,
                         data["common"]["nominal"], ok)
        if len(history) == len(pairs):
            return dict(center=z, updates=history, next=step)
        _update(step, pairs[len(history)], history, train, scale, threshold, ok)
        z = step["after"]
        history.append(step)
    return dict(center=z, updates=history, next=None)


if __name__ == "__main__":
    if MANIFEST.exists():
        if scenarios() != generate():
            raise SystemExit("manifest differs from frozen generator")
        print("scenarios.json verified")
    else:
        # Preserve one human-readable line per paired proposal.
        config = generate()
        trains = config.pop("train")
        header = json.dumps(config, ensure_ascii=False)[:-1]
        blocks = [json.dumps(seed)+": [\n  "+",\n  ".join(map(json.dumps, rows))+"\n]"
                  for seed, rows in trains.items()]
        MANIFEST.write_text(header+',\n"train": {\n'+",\n".join(blocks)+"\n}}\n", encoding="utf-8")
