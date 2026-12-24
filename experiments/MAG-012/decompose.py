"""Offline diagnostics only. Never calls the optimizer or simulator.
Pass one scored time series at a time for a single design, surface and solver.
One endpoint at each phase, first and last included. X values are in mm.
"""
import argparse, csv, json
from pathlib import Path
import numpy as np


def cycle_table(x, n):
    x = np.asarray(x, dtype=float)
    if n < 4 or n % 4 or x.ndim != 1 or x.size <= n or (x.size - 1) % n or not np.all(np.isfinite(x)):
        raise ValueError("Require k*n+1 finite samples with n divisible by 4 and k >= 1")
    dx = np.diff(x).reshape(-1, n)
    q = dx.reshape(len(dx), 4, n // 4).sum(2)
    f = dx.clip(min=0).sum(1)
    b = (-dx).clip(min=0).sum(1)
    net = x[n::n] - x[:-1:n]
    np.testing.assert_allclose(q.sum(1), net, atol=1e-10, rtol=1e-10)
    np.testing.assert_allclose(f-b, net, atol=1e-10, rtol=1e-10)
    return [dict(cycle=i+1, **{f"q{j+1}_mm":float(q[i,j]) for j in range(4)},
                 forward_mm=float(f[i]), retreat_mm=float(b[i]), J_mm=float(net[i])) for i in range(len(dx))]


def first_harmonic(x, n):
    # Pooling the variance over all cycles also penalizes nonrepeating signals.
    a = x[:-1].reshape(-1, n)
    c = np.fft.rfft(a, axis=1)[:,1]*(2/n)
    amp = c.mean()
    var = np.var(a)
    frac = float(abs(amp)**2 / (2*var)) if var > 0 else 0.
    return amp, min(1.,frac), [float(abs(v)) for v in c], c


def analyze(x, n, left=None, right=None, share=None, *, floor_L=None, floor_w=None):
    x = np.asarray(x,dtype=float)
    cycles = cycle_table(x, n)
    out = dict(intervals_per_cycle=n, cycles=cycles,
               means={k:float(np.mean([r[k] for r in cycles])) for k in cycles[0] if k!='cycle'})
    if any(v is None for v in (left,right,share)):
        out['wave_status']='missing_stations_or_support'
        return out
    l,r,w = [np.asarray(v,dtype=float) for v in (left,right,share)]
    if any(v.shape!=x.shape for v in (l,r,w)):
        raise ValueError('Unsynchronized sampling')
    if not np.all(np.isfinite(np.stack([l,r,w]))):
        out['wave_status']='missing_samples_or_flight'
        return out
    if np.min(w)<0 or np.max(w)>1:
        raise ValueError('Support share outside [0,1]')
    L = r-l
    mid = (w[1:]+w[:-1])/2
    c = ((mid-.5)*np.diff(L)).reshape(-1,n).sum(1)
    s = (mid*np.diff(l)+(1-mid)*np.diff(r)).reshape(-1,n).sum(1)
    e = np.diff((x-.5*(l+r))[::n])
    np.testing.assert_allclose(c+s+e, [o['J_mm'] for o in cycles], atol=1e-9,rtol=1e-9)
    a,ra,as_,ac = first_harmonic(L,n)
    b,rb,bs,bc = first_harmonic(w,n)
    out.update(C_mm=float(np.mean(c)),S_mm=float(np.mean(s)),E_mm=float(np.mean(e)),
               A_mm=float(abs(a)),B_share=float(abs(b)),L_first_fraction=ra,w_first_fraction=rb)
    for i,o in enumerate(cycles):
        o.update(C_mm=float(c[i]),S_mm=float(s[i]),E_mm=float(e[i]),A_mm=as_[i],B_share=bs[i])
    if floor_L is None or floor_w is None:
        out['wave_status']='supply_measured_noise_floors'
        return out
    if not np.isfinite([floor_L,floor_w]).all() or min(floor_L,floor_w)<0:
        raise ValueError('Invalid noise floors')
    if len(cycles)<2 or min(ra,rb)<=0.5 or abs(a)<=floor_L or abs(b)<=floor_w:
        out['wave_status']='weak_or_nonrepeating'
        return out
    out['wave_status']='inspect_cycle_consistency_and_station_sensitivity'
    z = b*a.conjugate()
    out.update(D_deg=float(np.angle(z,deg=True)),C1_mm=float(np.pi*z.imag))
    for k,v in enumerate(bc*ac.conjugate()):
        if as_[k]>floor_L and bs[k]>floor_w:
            cycles[k]['D_deg']=float(np.angle(v,deg=True))
    return out


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("path",type=Path)
    p.add_argument("--n",type=int,required=True,help="Intervals per full cycle, e.g. 40")
    p.add_argument("--floor-L",type=float)
    p.add_argument("--floor-w",type=float)
    args=p.parse_args()
    with args.path.open(encoding='utf-8-sig',newline='') as f:
        rows=list(csv.DictReader(f))
    if not rows or [int(q['frame']) for q in rows]!=list(range(len(rows))):
        raise ValueError('Supply consecutive frames starting at zero')
    def col(k):
        return [float(row[k] or "nan") for row in rows] if k in rows[0] else None
    res=analyze(col("x_cm_mm"),args.n,col("x_L_mm"),col("x_R_mm"),col("w_left"),
                floor_L=args.floor_L,floor_w=args.floor_w)
    print(json.dumps(res,indent=2,allow_nan=False))


if __name__=="__main__":
    main()
