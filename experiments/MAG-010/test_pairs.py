"""Run exactly two directional pairs, after committing to the signed predictions."""
import hashlib
from lab import *
from concurrent.futures import ThreadPoolExecutor

def main():
    spec=OUT/'forecast.json'
    plan=read(spec)
    assert plan['version']==REV
    fingerprint=hashlib.sha256(spec.read_bytes()).hexdigest()
    start=OUT/'pair_plan.json'
    if start.exists():
        assert read(start)['forecast_sha256']==fingerprint
    else:
        put(start,dict(forecast_sha256=fingerprint,time=stamp(),radius=.06,
            boundaries=[[i,j] for i in [11,12,13] for j in [36,37,38]],
            gate='Both signed segment and total forecasts correct within 20%. Odd total and duration-adjusted contrast exceed 3x noise, even and dt changes, sign stable for all nine cuts. Waveform residual after scale and infinitesimal shift must exceed 10% of the response and 3x even in L2.'))
    jobs=[]
    for group,j in plan['selection'].items():
        row=plan['entries'][group][j]
        for sign in ('pos','neg'):
            assert row[sign]['cert']['feasible']
            jobs.append((group+'_'+sign,'U0',np.array(row[sign]['x'])))
    def run(a):return forward(*a)
    with ThreadPoolExecutor(max_workers=2) as pool:
        for r in pool.map(run,jobs):
            assert r['valid']
if __name__=='__main__':main()
