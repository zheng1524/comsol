"""Fixed-volume hierarchical beam. All dimensional quantities use SI."""
from pathlib import Path
import hashlib
import json
from time import perf_counter

import numpy as np
from scipy.linalg import solve_banded

ROOT = Path(__file__).resolve().parents[1]
CONFIG = json.loads((ROOT / "configs/beam.json").read_text(encoding="utf8"))


def digest(obj):
    return hashlib.sha256(json.dumps(obj, sort_keys=True).encode()).hexdigest()[:16]


def pad(x):
    if len(x) not in (2, 4, 8):
        raise ValueError("expected 2, 4 or 8 coordinates")
    return np.pad(np.asarray(x, dtype=float), (0, 8-len(x)))


def thickness(x, c):
    """Coordinate 0 controls spacing, 1 controls halves, 2:4 quarters, 4:8 eighths.

    Each signed coefficient multiplies the available symmetric split at that parent.
    This maps the full cube onto all admissible equal-volume thickness profiles.
    """
    z = pad(x)
    h = np.array([c["h_mean"]])
    for coeff in (z[1:2], z[2:4], z[4:8]):
        slack = c["h_span"] - np.abs(h-c["h_mean"])
        delta = coeff * slack
        h = np.column_stack([h+delta, h-delta]).ravel()
    return h


def placement(x, c):
    mods = c["modules"]
    lengths = np.array([m["length"] for m in mods])
    masses = np.array([m["length"]*m["width"]*m["height"]*m["density"] for m in mods])
    frac = masses[::-1] / masses.sum()
    center, margin = c["center"], c["margin"]
    lo = lengths.sum()/2 + c["gap"]
    hi = min((center-margin-lengths[0]/2)/frac[0],
             (c["L"]-margin-center-lengths[1]/2)/frac[1])
    if hi < lo:
        raise ValueError("no assembly interval")
    d = lo+(x[0]+1)*(hi-lo)/2
    centers = center + d * frac * [-1, 1]
    return lengths, masses, d, centers


def section(x, c):
    z = pad(x)
    if not np.all(np.isfinite(z)) or np.any(np.abs(z)>1):
        raise ValueError("outside coefficient bounds")
    h = thickness(z, c)
    length, W, H, t = (c[k] for k in ("L", "W", "H", "shell"))
    n = c["N"]
    if n % 8 or n < 8:
        raise ValueError("mesh must align with eight design regions")
    wi, hi = W-2*t, H-2*t
    w = c["w_mag"]
    if (h.min() < c["h_mean"]-c["h_span"]-1e-14 or
            h.max() > c["h_mean"]+c["h_span"]+1e-14 or h.max()>hi or
            abs(h.mean()-c["h_mean"])>1e-14):
        raise ValueError("thickness, packing or volume")
    lengths, masses, d, centers = placement(z, c)
    left, right = centers-lengths/2, centers+lengths/2
    if (left[0]<c["margin"]-1e-14 or right[1]>length-c["margin"]+1e-14 or
            left[1]-right[0]<c["gap"]-1e-14):
        raise ValueError("module installation")
    nodes = np.linspace(0, length, n+1)
    ds = length/n
    a = np.repeat(h, n//8)
    area_mag = w*a
    outer_I, inner_I = W*H**3/12, wi*hi**3/12
    K0 = (c["E_shell"]*(outer_I-inner_I) + c["E_gel"]*inner_I
          + (c["E_mag"]-c["E_gel"])*w*a**3/12)
    line = (c["rho_shell"]*(W*H-wi*hi)+c["rho_gel"]*wi*hi
            +(c["rho_mag"]-c["rho_gel"])*area_mag)
    compliance = 1/K0
    for m, start, end in zip(c["modules"], left, right):
        if w+m["width"]>wi or m["height"]>hi:
            raise ValueError("lateral channel packing")
        f = np.maximum(0, np.minimum(nodes[1:], end)-np.maximum(nodes[:-1], start))/ds
        K1 = K0 + (m["E"]-c["E_gel"])*m["width"]*m["height"]**3/12
        compliance += f*(1/K1 - 1/K0)
        line += f*(m["density"]-c["rho_gel"])*m["width"]*m["height"]
    meta = dict(h=h.tolist(), centers=centers.tolist(), module_masses=masses.tolist(),
                d=float(d), volume=float(area_mag.sum()*ds), mass=float(line.sum()*ds))
    return 1/compliance, line, area_mag, meta


def equilibrium(K, line, couple, c, theta):
    """Piecewise linear nodal angles, midpoint tangent, free end natural BC.

    Eliminate y by integrating downstream weight. Solve the tridiagonal symmetric
    Newton system for the free rotations. Residual is divided by mean(EI)/L.
    """
    ds = c["L"]/len(K)
    scale = K.mean()/c["L"]
    k = K/(ds*scale)
    tail = (np.cumsum(line[::-1])[::-1] - line/2) * ds*c["g"]
    f = (tail-couple)*ds/scale
    theta = theta.copy()
    for it in range(c["max_newton"]+1):
        mid = (theta[:-1]+theta[1:])/2
        bend = k*np.diff(theta)
        load = f*np.cos(mid)/2
        r = bend+load
        r[:-1] += -bend[1:]+load[1:]
        residual = float(np.max(abs(r)))
        if residual < c["tol"] or it == c["max_newton"]:
            return theta, dict(iterations=it, residual=residual, converged=residual<c["tol"])
        diag_load = -f*np.sin(mid)/4
        diag = k+diag_load
        diag[:-1] += k[1:]+diag_load[1:]
        off = -k[1:]+diag_load[1:]
        band = np.zeros((3,len(k)))
        band[0,1:], band[1], band[2,:-1] = off, diag, off
        theta[1:] -= solve_banded((1,1), band, r, check_finite=True)


def centerline(theta, ds):
    mid = (theta[:-1]+theta[1:])/2
    return np.r_[0,np.cumsum(np.cos(mid))*ds], np.r_[0,np.cumsum(np.sin(mid))*ds]


def evaluate(x, c=CONFIG, shapes=False):
    start = perf_counter()
    rec = dict(status="geometry", reason="", feasible=False, loads=[], J=None)
    try:
        K, rho, area, meta = section(x,c)
        rec.update(meta)
    except ValueError as e:
        return dict(rec, reason=str(e), solve_s=perf_counter()-start)
    ds = c["L"]/len(K)
    theta = np.zeros(len(K)+1)
    strain = 0.
    for i, frac in enumerate(c["fractions"]):
        try:
            theta, log = equilibrium(K,rho,c["Mr"]*area*c["B"]*frac,c,theta)
        except (ValueError, np.linalg.LinAlgError, FloatingPointError) as e:
            rec["loads"].append(dict(fraction=frac, converged=False, reason=str(e)))
            rec.update(status="numerical", reason=str(e))
            break
        rec["loads"].append(dict(log, fraction=frac))
        if not log["converged"]:
            rec.update(status="numerical", reason="Newton residual")
            break
        curvature = float(np.max(abs(np.diff(theta)))/ds)
        strain = max(strain, curvature*c["H"]/2)
        if i in (0,len(c["fractions"])-1):
            X,Y = centerline(theta,ds)
            label = "off" if i==0 else "on"
            rec["tip_"+label] = float(Y[-1])
            rec["curvature_"+label] = curvature
            if shapes:
                rec["line_"+label] = [X.tolist(),Y.tolist()]
            if not i:
                rec["sag"] = float(-Y.min()/c["L"])
    else:
        margins = [rec["sag"]-c["sag_limit"],strain-c["strain_limit"]]
        ok = max(margins)<=0
        rec.update(status="ok" if ok else "mechanical", reason=",".join(
            name for name,excess in zip(("sag","strain"),margins) if excess>0),
            feasible=bool(ok), J=rec["tip_on"]/c["L"], delta=rec["tip_on"]-rec["tip_off"],
            strain=float(strain), constraints=margins)
    return dict(rec, solve_s=perf_counter()-start)
