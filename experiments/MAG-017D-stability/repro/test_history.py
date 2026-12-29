"""Synthetic evidence tests. No production digest is changed on disk."""
import hashlib,json,tempfile
from pathlib import Path
from unittest.mock import patch
import history

def fake(name,nl=551,tf=None,at=551,header=True,done=True):
    lines=['M17 START 0.001 0.96']
    if header:
        lines.append('Step Time Stepsize Res Jac Sol Order Tfail NLfail LinErr LinRes')
    for i in range(1,962):
        tm=(i-.75*int(i>=at))/1000
        dt='.00025' if i==at else '.001'
        lines.append(f'{i} {tm:.8f} {dt} 12 11 10 2 {int(tf is not None and i>=tf)} {int(nl is not None and i>=nl)} 0 0')
    lines+=['M17 SOLVED 10','M17 DONE 11' if done else '',name]
    return ('\r\n'.join(lines)+'\r\n').encode('gb18030')

def run():
    with tempfile.TemporaryDirectory(dir=Path(__file__).resolve().parent) as tmp:
        root=Path(tmp)
        def read():
            d=history.review(root)
            json.dumps(d,allow_nan=False)
            return d
        assert read()['newton']=='auto' and read()['runs']['JA']['reason']=='missing_original_log'
        paths={k:root/'local'/'batch'/k/'batch.log' for k in ('JA','JXA')}
        for k,path in paths.items():
            path.parent.mkdir(parents=True)
            path.write_bytes(fake(k))
        assert read()['newton']=='auto' and read()['runs']['JA']['reason']=='sha256_mismatch'
        def synthetic():
            pins={k:hashlib.sha256(f.read_bytes()).hexdigest() for k,f in paths.items()}
            with patch.object(history,'_DIGESTS',pins):
                return read()
        assert synthetic()['newton']=='hnlin'
        for opts,reason in [
            (dict(nl=550),'no_matching_nlfail_increment'),
            (dict(nl=552),'no_matching_nlfail_increment'),
            (dict(nl=None),'no_matching_nlfail_increment'),
            (dict(tf=700),'tfail_present'),
            (dict(at=552),'first_retiming_mismatch'),
            (dict(header=False),'ambiguous_log'),
            (dict(done=False),'missing_or_duplicate_run_markers')]:
            paths['JXA'].write_bytes(fake('JXA',**opts))
            r=synthetic()
            assert r['newton']=='auto' and r['runs']['JXA']['reason']==reason,r
        paths['JA'].unlink()
        assert read()['newton']=='auto'
    print('PASS: old JA/JXA decision, missing/mismatched evidence, timing, NLfail, Tfail and header guards. Synthetic only.')

if __name__=='__main__':run()
