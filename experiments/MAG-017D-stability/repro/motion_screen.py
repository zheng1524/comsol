"""Drive-period and geometry checks for the fixed rig, after numerical validation.

Adapted from experiments/MAG-017C/{judge.py,protocol.json} @ 7e694d5.
Inputs use the original M17 DATA and NODE layouts, plus the 14-column MAG log.
No solver calls. Negative and zero S6 are reported observations. The caller must
check fixed internal steps and re-integrate field forces before using this screen.
"""
import numpy as np
from timing import (SAMPLE_MS, FRAMES_PER_CYCLE as FPC, START, LATE, LAST,
                    NFRAMES, PERIOD_MS)
from verify_points import basis


def _native(obj):
    if isinstance(obj, np.ndarray):
        return _native(obj.tolist())
    if isinstance(obj, np.generic):
        return _native(obj.item())
    if isinstance(obj, dict):
        return {k: _native(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [_native(v) for v in obj]
    if isinstance(obj, float) and not np.isfinite(obj):
        raise ValueError('non-finite motion result')
    return obj


def _markers(g, reference, u):
    """Q1 transfer at actual markers from the design, before adding floor offset."""
    from scipy.sparse import csr_matrix
    p = np.asarray(reference, float)
    if p.ndim != 2 or p.shape[1] != 3 or len(p) < 3 or not np.isfinite(p).all():
        raise ValueError('missing or invalid reference markers')
    ng = np.array([32, 6, 8])
    rel = (p - [-1., -1., -13.]) / (np.array([102., 20., 26.]) / ng)
    if np.any(rel < 0) or np.any(rel >= ng):
        raise ValueError('marker outside design grid')
    base = np.floor(rel).astype(int)
    c = np.indices((2, 2, 2)).reshape(3, -1).T
    nodes = np.ravel_multi_index((base[:, None] + c).transpose(2, 0, 1), ng + 1)
    ids = np.full(np.prod(ng+1), -1)
    ids[g['ids']] = np.arange(len(g['ids']))
    ids = ids[nodes]
    w = np.where(c, (rel - base)[:, None], 1 - (rel - base)[:, None]).prod(2)
    if np.any((ids < 0) & (w > 1e-8)):
        raise ValueError('marker outside active lattice')
    w[ids < 0] = 0
    op = csr_matrix((w.ravel(), ids.clip(0).ravel(), np.arange(len(p)+1)*8),
                    shape=(len(p), len(g['x'])))
    # u is a view of the displacement array in mm. Isolate small time chunks.
    def positions(i, j):
        a = u[i:j].transpose(1, 0, 2).reshape(len(g['x']), -1)
        delta = (op @ a).reshape(len(p), j-i, 3).transpose(1, 0, 2)
        return delta + p + [0., 1.2, 0.]
    return positions


def _rigid(g, p, u):
    # Equal-weight Kabsch fit with det(R)=+1, consistent with 017C.
    q = _markers(g, p, u)(0, NFRAMES)
    q -= q.mean(1, keepdims=True)
    x = p - p.mean(0)
    if np.linalg.matrix_rank(x) < 2:
        raise ValueError('insufficient rigid marker geometry')
    left, _, right = np.linalg.svd(q.transpose(0, 2, 1) @ x)
    left[:, :, 2] *= np.linalg.det(left @ right)[:, None]
    R = left @ right
    error = np.linalg.norm(q - x @ R.transpose(0, 2, 1), axis=2)
    return R, np.sqrt(np.mean(error**2, axis=1)).max(), error.max()


def _shell(g, u):
    from scipy.spatial import cKDTree
    p = np.asarray(g['shell_markers_mm'])
    positions = _markers(g, p, u)
    # Exact axis crossings for sampled penetration. Only self-contact is voxelized.
    take = np.unique(np.floor(p+.5).astype(int), axis=0, return_index=True)[1]
    floor, hits = np.empty(NFRAMES), []
    ref = p[take]
    for i in range(0, NFRAMES, 12):
        j = min(i+12, NFRAMES)
        q = positions(i, j)
        floor[i:j] = q[:, :, 1].min(1)
        for k, surface in enumerate(q[:, take, :]):
            pairs = cKDTree(surface).query_pairs(.52, output_type='ndarray')
            if len(pairs) and np.any(np.linalg.norm(ref[pairs[:, 0]]-ref[pairs[:, 1]],
                                                   axis=1) > 3.):
                hits.append(i+k)
    return floor, hits


def _jacobians(g, u):
    _, grad, _ = basis()
    dense = g['gauss'][:, :, :5].sum(2) >= .01
    if not dense.any():
        raise ValueError('no dense material points')
    js = np.empty((len(u), 4))
    for i, motion in enumerate(u):
        pts = (g['x'] + motion)[g['e']]
        F = np.einsum('eis,qit->eqst', pts, grad, optimize=True)
        J = np.linalg.det(F)
        js[i] = J.min(), J.max(), J[dense].min(), J[dense].max()
    return dict(min_J=js[:, 0].min(), max_J=js[:, 1].max(),
                min_J_ms=int(js[:, 0].argmin()) * SAMPLE_MS,
                min_material_J=js[:, 2].min(), max_material_J=js[:, 3].max())


def _mean(x):
    return float((x[:-1] + x[1:]).mean() * .5)


def _cycles(t, mag, cm, ratio, roll):
    rows = []
    fx = mag[:, 1] + mag[:, 4]
    fy = mag[:, 2] + mag[:, 5]
    for k in range(6):
        a = START + k*FPC
        b = a + FPC
        q = slice(a, b+1)
        # Same half-open lateral slip integration as 017C. Use both endpoints
        # for the trapezoidal impulses and load means.
        r = ratio[q]
        n = t[q, 7]
        loaded = r > .01
        center = np.divide(1000*t[q, 9], n, out=np.zeros_like(n), where=loaded)
        low = np.divide(t[q, 8], n, out=np.zeros_like(n), where=loaded)
        slip = SAMPLE_MS*np.sum(np.divide(t[q, 14], n, out=np.zeros_like(n),
                                          where=loaded)[:-1])
        trace = dict(sample_ms=SAMPLE_MS, N_mg=r,
                     cop_ref_X_mm=[x if z else None for x, z in zip(center, loaded)],
                     low_x_share=[x if z else None for x, z in zip(low, loaded)])
        dx = np.diff(cm[q, 0])
        rows.append(dict(
            cycle=k+1, from_ms=a*SAMPLE_MS, to_ms=b*SAMPLE_MS,
            dx_mm=cm[b, 0]-cm[a, 0], dz_mm=cm[b, 2]-cm[a, 2],
            slip_mm=slip, backtrack_mm=np.maximum(-dx, 0).sum(),
            peak_roll_deg=float(abs(roll[a:b]).max()) if roll is not None else None,
            peak_N_mg=r.max(), peak_N_ms=(a+int(r.argmax()))*SAMPLE_MS,
            mean_N_mg=_mean(r), left_sample_mean_N_mg=r[:-1].mean(),
            unloaded_samples=np.sum(r[:-1] <= 1e-8),
            cop_ref_min_mm=center[loaded].min() if loaded.any() else None,
            cop_ref_max_mm=center[loaded].max() if loaded.any() else None,
            share_low_x_impulse=_mean(t[q, 8])/_mean(n) if _mean(n) > 1e-12 else None,
            friction_x_impulse_mNs=_mean(t[q, 10])*PERIOD_MS,
            magnetic_x_impulse_mNs=_mean(fx[q])*PERIOD_MS,
            magnetic_y_impulse_mNs=_mean(fy[q])*PERIOD_MS,
            contact_trace=trace))
    return rows


def screen(g, raw, t, mag):
    """Return a JSON-safe motion screen. Missing design data leave checks pending.

    g may additionally contain battery_markers_mm, pcb_markers_mm, shell_markers_mm,
    static_ok. Marker coordinates follow MAG-017C geometry.surfaces(d)[j][::13]
    and solid.edge(a[0]), prior to the 1.2 mm vertical offset. Needs SciPy if
    markers are present. DATA and MAG include t in seconds. NODE starts with the
    zero-based frame index and component-major nodal displacements in nm.
    """
    raw, t, mag = (np.asarray(v, dtype=float) for v in (raw, t, mag))
    if (t.shape != (NFRAMES, 22) or mag.shape != (NFRAMES, 14) or
            raw.shape != (NFRAMES, 1+3*len(g['x'])) or
            not all(np.isfinite(v).all() for v in (raw, t, mag)) or
            np.any(t[:, 1] <= 0)):
        raise ValueError('motion input layout, finite values or mass')
    for values in (t, mag):
        np.testing.assert_allclose(values[:, 0], SAMPLE_MS*np.arange(NFRAMES)/1000,
                                   atol=1e-8, rtol=0)
    np.testing.assert_array_equal(raw[:, 0], np.arange(NFRAMES))
    u = raw[:, 1:].reshape(NFRAMES, 3, -1).transpose(0, 2, 1)*1e-6
    cm = t[:, 2:5]*1000/t[:, 1, None]
    cm_true = (g['mass']/g['mass'].sum()) @ (g['x']+u)
    cm_error = np.max(abs(cm - cm_true))
    ratio = t[:, 7]/(t[:, 1]*9.81)
    volumes = g['gauss'][:, :, :5].sum((0, 1))*np.prod(basis()[2])/8
    dil = np.max(abs(t[:, 12:14]*1e9/volumes[3:5]-1), axis=0)
    moment = (volumes[1:3] @ g['M'])*1e-9
    j = _jacobians(g, u)
    from stability import contact,P
    diag=contact(t)
    checks = dict(
        at_rest=None, mass=np.max(abs(t[:, 1]*1e6-g['mass'].sum())) < .01,
        centroid=cm_error < 1e-6, magnetization=np.max(abs(t[0, 5:7]-moment)) < 1e-7,
        contact=np.any(ratio[START:]>.01), geometry=bool(g['static_ok']) if 'static_ok' in g else None,
        noninverted=j['min_J'] > 0, material=j['min_material_J'] > .5 and j['max_material_J'] < 1.6,
        device_volume=dil.max() < .10, device_shape=None,
        upright=None, tilt=None, self_contact=None, penetration=None)
    result = dict(stability=diag, jacobian=j, cm_error_mm=cm_error, device_volume_error=dil,
                  contact_peak_N_mg=ratio.max(), peak_roll_deg=None,
                  support_coord='Undeformed X (mm); low X means X < 50 mm. Null below 1% of weight.',
                  sampled_ms=SAMPLE_MS)
    roll = None
    if all(k in g for k in ('battery_markers_mm', 'pcb_markers_mm')):
        devices = [_rigid(g, np.asarray(g[k]), u)
                   for k in ('battery_markers_mm', 'pcb_markers_mm')]
        rms, peak = np.array([v[1:] for v in devices]).T
        A = devices[1][0]
        roll = np.degrees(np.unwrap(np.arctan2(A[:, 2, 1], A[:, 1, 1])))
        checks.update(device_shape=rms.max() < .15 and peak.max() < .50,
                      upright=A[:, 1, 1].min() > 0, tilt=abs(roll).max() <= 12.)
        result.update(rigid_rms_mm=rms, rigid_peak_mm=peak, peak_roll_deg=abs(roll).max())
    if 'shell_markers_mm' in g:
        floor, hits = _shell(g, u)
        checks.update(self_contact=not hits, penetration=floor.min() > -.25)
        if roll is not None:
            checks['at_rest'] = (abs(u[0]).max() == 0 and
                                 abs(np.radians(roll[0])) < 1e-9 and floor[0] > 0)
        result.update(minimum_shell_y_mm=floor.min(), self_contact_frames=hits)
    cycles = _cycles(t, mag, cm, ratio, roll)
    for k,row in enumerate(cycles):
        row.update(diag['by_cycle'][k])
        if roll is not None:
            a=START+k*FPC
            row['peak_roll_deg']=np.max(abs(roll[a:a+FPC+int(k==5)]))
    dx6 = np.array([r['dx_mm'] for r in cycles])
    total = cm[LAST, 0]-cm[START, 0]
    np.testing.assert_allclose(dx6.sum(), total, atol=1e-10, rtol=0)
    dx = dx6[2:]
    early, late = dx[:2].mean(), dx[2:].mean()
    slow = (late < .75*early and early-late > .08) or (
        dx[-1] < dx[-2] < dx[-3] and dx[-1] < .70*dx.max() and dx.max()-dx[-1] > .08)
    dz = np.array([r['dz_mm'] for r in cycles])
    slip = np.array([r['slip_mm'] for r in cycles])
    fast = (abs(dz) > .35) & (slip > .50)
    slide = np.any(fast[1:] & fast[:-1] & (dz[1:]*dz[:-1] > 0))
    side = max(abs(cm[i:, 2]-cm[i, 2]).max() for i in (START, LATE))
    unloaded = ratio[START:] <= 1e-8
    # Keep legacy left sample mean as a trace. Fixed-rig decision uses the same
    # trapezoidal window for contact and magnetic force, plus momentum closure.
    support = _mean(ratio[LATE:])
    m = t[LATE:, 1].mean()
    vy = t[:, 15]/t[:, 1]
    fy = mag[LATE:, 2]+mag[LATE:, 5]
    duration = (LAST-LATE)*SAMPLE_MS/1000
    expected = 1 + (vy[LAST]-vy[LATE])/(9.81*duration) - _mean(fy)/(m*9.81)
    checks.update(diag['passed'])
    checks.update(
        balance_valid=abs(support-expected)<=P['balance_error_bw'],mean_support=.8 < support < 1.2 and .8 < expected < 1.2,
        side=side <= 2 and not slide,
        steady=not slow, net=np.all(dx > 0) and total>0)
    failed = [k for k, v in checks.items() if v is not None and not v]
    pending = [k for k, v in checks.items() if v is None]
    status = 'incomplete' if pending else ('not_eligible' if failed else 'eligible')
    invalid={'at_rest','mass','centroid','geometry','magnetization','noninverted','material',
             'device_volume','device_shape','penetration','self_contact','balance_valid','preload_settled'}
    if pending or invalid.intersection(failed):route='HOLD'
    elif not failed:route='CANDIDATE'
    elif not (set(failed)-{'net','steady'}):route='PERFORMANCE_ONLY'
    else:route='REPAIR_ONLY'
    result.update(
        route=route,S6_mm=total, last2_mean_mm=late, cycles=cycles, status=status,
        eligible=status == 'eligible', failed=failed, pending=pending, checks=checks,
        slip_mm=slip.sum(), sustained_slide=slide, peak_side_mm=side,
        unloaded_samples=unloaded.sum(), preload_dx_mm=cm[START, 0]-cm[0, 0],
        steady_support_mg=support, momentum_support_mg=expected,
        left_sample_support_mg=ratio[LATE:LAST].mean(), support_residual_mg=support-expected)
    return _native(result)
