"""Read-only decision using the two original MAG-017C 7e694d5 log files.
Run before launching any new cases. No scoring, reruns or changes to prior files.
"""
import hashlib
from pathlib import Path
from step_audit import inspect_steps

# SHA-256 of the complete Windows log bytes including CRLF, pinned to 7e694d5.
_DIGESTS = {
    'JA': 'f2d928db0d5caafecb80d337ce0700b44d534e1a46db03f2b3ba3bfcd6b8b77d',
    'JXA': 'b1cc514f1a3b9e62a65a3d5898e5d0855fd75f6ea1137f27bb4eebdc8a83ac8b',
}


def _diagnosis(a):
    if a['needs_offline_review']:
        return 'ambiguous_log'
    ev=a['evidence']
    if (ev['records']!=961 or not ev['last'] or ev['last']['step']!=961
            or abs(ev['last']['t_ms']-960.25)>1.e-5):
        return 'legacy_sequence_mismatch'
    if a['first_tfail'] or ev['last']['tfail']!=0:
        return 'tfail_present'
    first=a['first_retiming']
    if (not first or first['step']!=551 or abs(first['t_ms']-550.25)>1.e-5
            or abs(first['dt_ms']-.25)>1.e-7):
        return 'first_retiming_mismatch'
    nl=a['first_nlfail']
    if (not nl or nl['line']!=first['line'] or nl['step']!=551
            or nl['previous_count']!=0 or nl['nlfail']<=0):
        return 'no_matching_nlfail_increment'
    return 'verified_nlfail_at_first_retiming'


def _one(prior,name):
    record=dict(verified=False,expected_sha256=_DIGESTS[name])
    try:
        data=(Path(prior)/'local'/'batch'/name/'batch.log').read_bytes()
    except FileNotFoundError:
        return dict(record,reason='missing_original_log')
    except (OSError,TypeError,ValueError) as exc:
        return dict(record,reason='unavailable_original_log',error_type=type(exc).__name__)
    record['actual_sha256']=hashlib.sha256(data).hexdigest()
    if record['actual_sha256']!=record['expected_sha256']:
        return dict(record,reason='sha256_mismatch')
    try:lines=data.decode('utf-8-sig').splitlines()
    except UnicodeDecodeError:lines=data.decode('gb18030',errors='replace').splitlines()
    markers=[s.split()[1] for s in lines if s.startswith(('M17 START ','M17 SOLVED ','M17 DONE '))]
    if markers!=['START','SOLVED','DONE']:
        return dict(record,reason='missing_or_duplicate_run_markers')
    try:
        audit=inspect_steps(lines,expected=960)
        reason=_diagnosis(audit)
    except (ValueError,KeyError,IndexError,TypeError,ArithmeticError) as exc:
        return dict(record,reason='parse_error',error_type=type(exc).__name__)
    return dict(record,verified=reason=='verified_nlfail_at_first_retiming',reason=reason,
                first_retiming=audit['first_retiming'],first_nlfail=audit['first_nlfail'],
                first_tfail=audit['first_tfail'],evidence=audit['evidence'])


def review(prior):
    """Return a JSON-safe, batch-wide recommendation. Missing evidence defaults to auto."""
    records={k:_one(prior,k) for k in ('JA','JXA')}
    verified=all(v['verified'] for v in records.values())
    return dict(newton='hnlin' if verified else 'auto',
                reason='both_nlfail_at_550_25_ms_without_tfail' if verified else 'insufficient_or_conflicting_evidence',
                prior_commit='7e694d5e3583e71ef666d156ff59681f548efe56',runs=records)


if __name__=='__main__':
    import argparse,json
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--prior',type=Path,required=True)
    print(json.dumps(review(p.parse_args().prior),ensure_ascii=False,allow_nan=False,indent=2))
