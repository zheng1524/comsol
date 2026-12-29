"""MAG-017C 7e694d5, 540–561 ms. Read-only diagnostics, no score or solver.
python contact_window.py --prior <experiments/MAG-017C> --out <new.csv>
Reference X is the undeformed coordinate, split at 50 mm per Robot17.java.
"""
import argparse
import csv
import hashlib
import io
import json
from pathlib import Path
import sys
import numpy as np

BASE_HASH = '9569e9722a60bd44237ead996fe4f1f2afc507cda5f100f49ff972092e6a1456'
HEADER = ('run', 'design', 'source_sha256', 't_ms', 'N_total_N', 'N_Xlt50_N',
          'N_Xge50_N', 'share_Xlt50_pct', 'share_Xge50_pct',
          'support_center_ref_X_mm', 'N_over_mg', 'vy_cm_mm_s')


def sources(prior):
    a = prior/'study/evidence/A8A.npz'
    raw = a.read_bytes()
    if hashlib.sha256(raw).hexdigest() != BASE_HASH:
        raise ValueError(f'{a} is not the A8A archive at 7e694d5')
    with np.load(io.BytesIO(raw), allow_pickle=False) as archive:
        yield 'A8A', BASE_HASH, archive['data']
    for run in ('JA', 'JXA'):
        if prior is None or not (prior/'local/batch'/run/'batch.log').is_file():
            print(f'SKIP {run}: no local batch.log supplied', file=sys.stderr)
            continue
        events = json.loads((prior/'study/branches.json').read_text('utf-8-sig'))['JOINT']['events']
        expected = {e['log_hash'] for e in events if e.get('affected') == run and e.get('log_hash')}
        # native.py uses common.filehash on the original bytes, including CRLF.
        raw = (prior/'local/batch'/run/'batch.log').read_bytes()
        digest = hashlib.sha256(raw).hexdigest()
        if expected != {digest}:
            raise ValueError(f'{run}: missing or inconsistent snapshot hash in study/branches.json')
        lines = raw.decode('gb18030', errors='replace').splitlines()
        if not all(any(s.startswith('M17 '+key+' ') for s in lines) for key in ('SOLVED', 'DONE')):
            raise ValueError(f'{run}: incomplete log')
        yield run, digest, np.asarray([s[9:].split() for s in lines if s.startswith('M17 DATA ')], float)


def rows(run, digest, data):
    if data.shape != (321, 22) or not np.isfinite(data).all():
        raise ValueError(f'{run}: invalid M17 DATA records')
    np.testing.assert_allclose(data[:, 0], .003*np.arange(321), rtol=0, atol=1e-9)
    np.testing.assert_allclose(data[:, 1], .0176828, rtol=0, atol=1e-8)
    for r in data[180:188]:
        # t, mass, ..., integrated pn, pn at X<50, pn*X, ..., integrated massD*rv.
        n, low, first = r[7:10]
        if n < 0 or low < -1e-12 or low > n + 1e-12:
            raise ValueError(f'{run}: inconsistent normal load at {r[0]} s')
        share = (100*low/n, 100*(n-low)/n, 1000*first/n) if n > 1e-12 else ('', '', '')
        yield (run, 'B1' if run == 'A8A' else 'B2', digest, round(1000*r[0]),
               n, low, n-low, *share, n/(9.81*r[1]), 1000*r[15]/r[1])


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--prior', required=True, type=Path, help='017C root with study/ and optional local/batch/')
    p.add_argument('--out', type=Path, required=True, help='new diagnostic CSV, never overwritten')
    args = p.parse_args()
    records = [row for a in sources(args.prior) for row in rows(*a)]
    with args.out.open('x', newline='', encoding='utf-8-sig') as stream:
        w = csv.writer(stream)
        w.writerow(HEADER)
        w.writerows(records)
    print(f'{len(records)} diagnostic rows written to {args.out}. No score computed.')


if __name__ == '__main__':
    main()
