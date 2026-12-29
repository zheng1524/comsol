"""Linearized stability-constrained trust step for a small orthonormal design basis.

Offline proposal only. This module neither computes adjoints nor accepts a physical
design. g points toward greater forward displacement per cycle. H[i] points
toward larger signed constraint c[i]. A corrective step thus tends toward -H[i].
"""
import numpy as np
from scipy.optimize import minimize

TOL = 1.e-8  # numerical residual only, never an experimental or acceptance threshold


def _data(g, H, c, delta):
    g, H, c = [np.asarray(v, dtype=float) for v in (g, H, c)]
    if g.ndim != 1 or not g.size or c.ndim != 1:
        raise ValueError("g and c must be vectors, with at least one coordinate")
    if not H.size and not c.size and H.shape == (0,):
        H = H.reshape(0, g.size)
    if (H.shape != (c.size, g.size) or np.ndim(delta) or not np.isfinite(delta)
            or not 0 < delta <= 2 or not all(np.isfinite(v).all() for v in (g, H, c))):
        raise ValueError("expected finite normalized data, H.shape=(len(c),len(g)), 0 < delta <= 2")
    return g, H, c, float(delta)


def _worst(c):
    return float(np.max(c, initial=0.))


def linear_check(g, H, c, delta, s):
    """Re-evaluate a signed step in the original normalized basis after repair.

    Outside-basis reconstruction errors still require a full physical-space check.
    Linear predictions alone do not establish experimental significance.
    """
    g, H, c, delta = _data(g, H, c, delta)
    s = np.asarray(s, dtype=float)
    if s.shape != g.shape or not np.isfinite(s).all():
        raise ValueError("signed step missing or invalid")
    cur = _worst(c)
    predicted = c + H @ s
    gain, drop, r = float(g @ s), cur - _worst(predicted), float(np.linalg.norm(s))
    if not np.isfinite(predicted).all() or not np.isfinite([gain, drop, r]).all():
        raise ValueError("nonfinite prediction")
    guards = bool(np.all(predicted <= np.maximum(c, 0.) + TOL))
    progress = drop > TOL if cur > 0. else gain > TOL
    return dict(mode="restore" if cur > 0. else "advance", radius=r, worst=cur,
                predicted_gain=gain, predicted_c=predicted.tolist(), predicted_drop=drop,
                linear_ok=bool(guards and progress and r <= delta * (1 + TOL)))


def _solve(cost, A, b, z0, n):
    """Linear objective over a unit ball and halfspaces A z <= b."""
    scales = np.maximum(np.abs(b), np.linalg.norm(A, axis=1))
    keep = scales > 0.
    A, b = A[keep] / scales[keep, None], b[keep] / scales[keep]
    def ball(z):
        return 1. - z[:n] @ z[:n]
    def ball_jac(z):
        v = np.zeros_like(z)
        v[:n] = -2. * z[:n]
        return v
    constraints = [dict(type='ineq', fun=ball, jac=ball_jac)]
    if len(b):
        constraints.append(dict(type='ineq', fun=lambda z: b - A @ z, jac=lambda z: -A))
    result = minimize(lambda z: cost @ z, z0, jac=lambda z: cost, method="SLSQP",
                      constraints=constraints, options=dict(ftol=1.e-9, maxiter=300))
    if (not result.success or not np.isfinite(result.x).all() or ball(result.x) < -TOL
            or np.any(A @ result.x - b > TOL)):
        return None
    return result.x


def propose(g, H, c, delta):
    """Choose restoration first when any c>0, otherwise maximize predicted advance.

    'proposal' alone carries a step. Other results block a forward trial.
    """
    g, H, c, delta = _data(g, H, c, delta)
    n, v = g.size, _worst(c)
    size = np.linalg.norm(g)
    M = H * delta
    if not np.isfinite(size) or not np.isfinite(M).all():
        raise ValueError("rescale excessive input")
    def stop(reason):
        return dict(status=reason, mode='restore' if v else 'advance', step=None,
                    predicted_gain=None, predicted_c=None, predicted_drop=None)
    if not v and size == 0.:
        return stop("zero_gain_gradient")
    y = np.zeros(n)
    limit = np.maximum(c, 0.)
    if v:
        if v <= TOL:
            return stop("violation_below_resolution")
        pos = c > 0.
        if np.any((c == v) & ~np.any(H != 0., axis=1)):
            return stop("zero_worst_gradient")
        # z = [y,t], s = delta*y. Minimize t>=0 enforcing c+M y <= v*t
        # on violated rows and c+M y <= max(c,0) on every row.
        A = np.vstack([np.c_[M, np.zeros(c.size)],
                       np.c_[M[pos], -np.full(pos.sum(), v)],
                       np.r_[np.zeros(n), -1.]])
        b = np.r_[limit-c, -c[pos], 0.]
        z = _solve(np.r_[np.zeros(n), 1.], A, b, np.r_[y, 1.], n)
        if z is None:
            return stop("restoration_solver_failed")
        y = z[:n]
        best = _worst(c + M @ y)
        if v-best <= TOL:
            return stop("no_common_descent")
        # Never grant more than TOL of secondary slack on the minimax optimum.
        # All original componentwise no-worsening guards remain in force.
        cap = 0. if best <= TOL else best + min(TOL, .001*(v-best))
        limit = np.minimum(limit, cap)
    if size:
        y = _solve(-g/size, M, limit-c, y, n)
        if y is None:
            return stop("advance_solver_failed")
    s = y * delta
    check = linear_check(g, H, c, delta, s)
    if not check["linear_ok"] or np.any(c + H @ s > limit + TOL):
        return stop("no_verified_linear_progress")
    return dict(status="proposal", step=s.tolist(), **check)
