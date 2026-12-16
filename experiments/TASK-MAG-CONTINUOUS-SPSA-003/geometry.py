"""003 reference section in mm. No voxelization or finite-element data here.

audit() checks the continuous proposal before CAD. Independently compare its
reference moments to integrals over the domains actually built in COMSOL.
"""
import numpy as np

ORDER = ("m1", "h1", "t0", "t1", "b", "p", "m2", "h2", "t2")
L, W, COVER = 24., 3., .20
RHO = dict(soft=1050., magnetic=1550., battery=2350., pcb=1800.)  # kg/m³
TARGET = dict(soft=174., magnetic=96., battery=18., pcb=6.)
_K = np.pi / L


def _vector(z):
    z = np.asarray(z, dtype=float)
    if z.shape == (6,):
        z = np.concatenate((z, np.zeros(3)))
    if z.shape != (9,) or not np.isfinite(z).all():
        raise ValueError("expected 6 or 9 finite design coefficients")
    return z


def _base(x, A):
    # The arch is nonzero only on the central half.
    return A * np.maximum(0., -np.cos(2 * _K * x))**4


def profiles(z, x, A=.5):
    """y_min, magnetic lower and upper surfaces, y_max (mm), theta (rad)."""
    m1, h1, t0, t1, _, _, m2, h2, t2 = _vector(z)
    x = np.asarray(x, dtype=float)
    c1, c2 = np.cos(_K * x), np.cos(2 * _K * x)
    bottom = _base(x, A)
    top = bottom + (49/12 + .35*h1*c1 + .25*h2*c2)
    magnetic = 4/3 + .30*m1*c1 + .20*m2*c2
    theta = np.pi/2 * (1 + np.tanh((x/L - .5)/.06) / np.tanh(.5/.06))
    theta += np.deg2rad(15*t0 + 25*t1*c1 + 15*t2*c2)
    return bottom, top - COVER - magnetic, top - COVER, top, theta


def modules(z, A=.5):
    """Battery, PCB tuples (center X, center Y, length, height), all in mm."""
    b, p = _vector(z)[4:6]
    ans = []
    for x, w, h in ((4.5+b, 3., 2.), (19.5+1.5*p, 2., 1.)):
        # Exact maximum over the footprint for A >= 0.
        y = _base(np.clip(L/2, x-w/2, x+w/2), A) + .20 + h/2
        ans.append((float(x), float(y), w, h))
    return ans


def _minimum(mean, a, b):
    """Exact minimum of mean + a*cos(kx) + b*cos(2kx) on 0..L."""
    if b > 0 and abs(a) < 4*b:
        return float(mean - b - a*a/(8*b))
    return float(mean + b - abs(a))


def _clearance(x, gap, left, right, curvature):
    """Conservative Euclidean gap from a module to material on one side.

    Both module ends are nodes in x. The horizontal offset d from [left,right]
    is therefore affine on each chord. Distance squared on a chord is
    d² + max(gap,0)². A minimum occurs at an endpoint or at the projection
    onto the line (d,gap) when gap is positive. The chord-to-curve error is
    bounded by max|y''| * max(dx)² / 8, also bounding the distance error.
    """
    d = x - np.clip(x, left, right)
    dd, dg = np.diff(d), np.diff(gap)
    den = dd*dd + dg*dg
    t = np.divide(-(d[:-1]*dd + gap[:-1]*dg), den,
                  out=np.zeros_like(den), where=den > 0).clip(0., 1.)
    end = (d*d + np.maximum(gap, 0.)**2).min()
    inside = ((d[:-1]+t*dd)**2 + np.maximum(gap[:-1]+t*dg, 0.)**2).min()
    return float(max(0., np.sqrt(min(end, inside)) - curvature*np.diff(x).max()**2/8))


def _check(z, A):
    reasons = []
    if (np.abs(z) > 1).any() or not np.isfinite(A) or A < 0:
        return dict(reasons=["parameter_bounds"])
    m1, h1, _, _, _, _, m2, h2, _ = z
    a, b = .35*h1 - .30*m1, .25*h2 - .20*m2
    web = _minimum(49/12-COVER-4/3, a, b)
    mag = _minimum(4/3, .30*m1, .20*m2)
    if mag < .30:
        reasons.append("magnetic_thickness")
    if web < .15 or COVER < .15:
        reasons.append("soft_connection")
    boxes = modules(z, A)
    edges = [(xc-w/2, xc+w/2) for xc, _, w, _ in boxes]
    if edges[1][0]-edges[0][1] < .15:
        reasons.append("module_separation")
    # For the gap certificate only. Neither geometry nor mass uses this grid.
    x = np.sort(np.r_[np.linspace(0., L, 4097), np.ravel(edges)])
    y0, ym = profiles(z, x, A)[:2]
    k0 = 4*A*(2*_K)**2
    km = k0 + _K**2 * (abs(a)+4*abs(b))
    gaps = {}
    for name, (_, yc, _, h), (lo, hi) in zip(("battery", "pcb"), boxes, edges):
        # Clearance to the top follows from clearance to the magnetic layer.
        gaps[name] = dict(bottom=_clearance(x, yc-h/2-y0, lo, hi, k0),
                          magnetic=_clearance(x, ym-yc-h/2, lo, hi, km),
                          end=min(lo, L-hi))
        for key, val in gaps[name].items():
            if val < .15:
                reasons.append(f"{name}_{key}_clearance")
    return dict(reasons=reasons, min_magnetic_mm=mag, min_web_mm=web,
                gap_lower_bound_mm=gaps, modules_mm=boxes)


def feasible(z, A=.5):
    try:
        return not _check(_vector(z), float(A))["reasons"]
    except (ValueError, TypeError):
        return False


# Integrate the smooth pieces separately, including the joins of the arch.
_g, _w = np.polynomial.legendre.leggauss(32)
_xq = np.r_[3+3*_g, 12+6*_g, 21+3*_g]
_wq = np.r_[3*_w, 6*_w, 3*_w]


def audit(z, A=.5):
    """JSON-ready, continuous, undeformed section audit. No scores."""
    try:
        z, A = _vector(z), float(A)
        info = _check(z, A)
    except (ValueError, TypeError) as exc:
        info = dict(reasons=[str(exc)])
    info["feasible"] = False
    if info["reasons"]:
        return info  # no material budget is attributed to intersecting parts

    def moments(lo, hi):
        da = (hi-lo)*_wq
        return np.array([da.sum(), da@_xq, da@((lo+hi)/2)])

    y0, ml, mu, y1, _ = profiles(z, _xq, A)
    parts = dict(magnetic=moments(ml, mu))
    for name, (x, y, w, h) in zip(("battery", "pcb"), info["modules_mm"]):
        parts[name] = w*h * np.array([1., x, y])
    parts["soft"] = moments(y0, y1) - sum(parts.values())
    area = {k: float(parts[k][0]) for k in RHO}
    volume = {k: W*area[k] for k in RHO}
    center = {k: (parts[k][1:]/area[k]).tolist() for k in RHO}
    mass = {k: volume[k]*RHO[k]/1000 for k in RHO}
    total = sum(mass.values())
    com = sum(mass[k]*np.array(center[k]) for k in RHO)/total
    if any(abs(volume[k]/TARGET[k]-1) > .005 for k in RHO):
        info["reasons"].append("continuous_volume")
    info.update(feasible=not info["reasons"], area_mm2=area, volume_mm3=volume,
                centroid_mm=center, mass_mg=mass, total_mass_mg=total, com_mm=com.tolist())
    return info
