"""Validate this closed, stopped batch from published files alone. No solver, no writes."""
from pathlib import Path
import csv, hashlib, json, re, math, struct
from step_audit import inspect_steps
HERE=Path(__file__).resolve().parent
ROOT=HERE.parent
E=ROOT/'evidence'
R=ROOT/'report'
def digest(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()
def obj(name):
    return json.loads((E/name).read_text(encoding='utf-8-sig'))
def table(p):
    with p.open(encoding='utf-8-sig') as f:return list(csv.DictReader(f))
def check():
    if not __debug__:raise RuntimeError('Use Python without -O')
    manifest=ROOT/'MANIFEST.sha256'
    if manifest.exists():
        for s in manifest.read_text(encoding='utf8').splitlines():
            sha,fn=s.split('  ',1)
            assert digest(ROOT/fn)==sha,fn
    plan=obj('plan.json');pins=obj('source_fingerprints.json')
    assert digest(E/'plan.json')==obj('plan.sha.json')['sha256']
    assert digest(E/'inputs.json')==plan['signature']['inputs']
    assert plan['history']==obj('diagnosis.json') and plan['newton']=='hnlin'
    assert plan['cores']==8 and len(plan['signature']['source'])==15
    for fn,sha in plan['signature']['source'].items():
        public=digest(HERE/fn)
        assert pins['critical'][fn]=={'original':sha,'published':public}
        assert (fn=='screen_batch.py')==(sha!=public)
    rules=obj('policy.json')
    body=b''.join((HERE/k).read_text(encoding='utf-8-sig').encode('utf-8')
                   for k in ('limits.json','stability.py','motion_screen.py'))
    assert rules['id']==hashlib.sha256(body).hexdigest()
    assert rules['fixture_id']==plan['signature']['fixture_id']==obj('inputs.json')['fixture_id']
    codes=plan['order'];assert codes==['B0','C0','D0','N0','G0','R0','H0']
    inp=obj('inputs.json')['cases']
    assert [c for c,v in inp.items() if v['matches_prior_table'] is True]==['B0','C0','D0','N0','R0']
    assert inp['B0']['table']==inp['C0']['table']
    assert [v['code'] for v in table(E/'layout.csv')]==codes
    assert [v['design'] for v in table(E/'static.csv')]==codes
    for c,v in plan['history']['runs'].items():
        assert v['verified'] and v['expected_sha256']==v['actual_sha256']
        assert v['first_tfail'] is None and v['first_nlfail']['line']==v['first_retiming']['line']
        old=[r for r in table(E/'old_steps.csv') if r['code']==c]
        assert len(old)==22
        for k in [550,551,552]:
            row=next(r for r in old if int(r['step'])==k)
            assert float(row['t_ms'])==(k if k==550 else k-.75)
            assert float(row['dt_ms'])==(.25 if k==551 else 1.)
            assert int(row['nlfail'])==int(k>550) and int(row['tfail'])==0
    assert len(table(E/'old_contact.csv'))==24
    ledger=table(E/'ledger.csv');summary=table(R/'summary.csv')
    assert [v['code'] for v in ledger]==[r['code'] for r in summary]==codes
    assert [r['state'] for r in ledger]==['STOPPED']+['UNSTARTED']*6
    assert [r['state'] for r in summary]==['STOPPED']+['MISSING']*6
    assert [int(v['launches']) for v in ledger]==[1,0,0,0,0,0,0]
    for r in summary:
        assert r['run_id']==inp[r['code']]['run_id']
        assert all(not val for k,val in r.items() if k not in ('code','state','run_id'))
    for key in ('events','sensitivity','cycles','work'):
        assert (R/(key+'.csv')).stat().st_size>50 and table(R/(key+'.csv'))==[]
    ev=obj('B0_endpoint.json');issue=obj('B0_step_issue.json')
    assert ev['manifest']['fixture_id']==rules['fixture_id'] and ev['manifest']['sha_table']==inp['B0']['table']
    assert ev['frames']==dict(DATA=1201,MAG=1201,NODE=1201)
    assert not ev['motion_audit'] and not ev['rankable'] and ev['status']=='STOPPED'
    assert issue['first_issue']==dict(kind='incomplete_or_extra_step_count',line=None,observed=1201,expected=1200)
    steps=table(E/'B0_steps.csv');outputs=table(E/'B0_output_index.csv')
    assert len(steps)==len(outputs)==1201
    # Reformat numeric columns only to exercise the released step-count gate.
    # These rows are not a replacement for the original logs.
    cols='step t_ms dt_ms res jac sol order tfail nlfail'.split()
    numeric=['Step Time Stepsize Res Jac Sol Order Tfail NLfail']
    for n,v in enumerate(steps,1):
        assert int(v['step'])==n and abs(float(v['t_ms'])-n)<1.e-6 and float(v['dt_ms'])==1
        assert v['tfail']==v['nlfail']=='0'
        numeric.append(' '.join(str(float(v[k])/1000) if k in ('t_ms','dt_ms') else v[k] for k in cols))
    gate=inspect_steps(numeric,expected=1200)
    assert not gate['ok'] and gate['first_issue']==issue['first_issue']
    assert all(gate[k] is None for k in ('first_retiming','first_tfail','first_nlfail'))
    assert int(steps[-1]['line'])==ev['first_extra']['line']==18517
    added={k:int(steps[-1][k])-int(steps[-2][k]) for k in ['res','jac','sol']}
    assert added==ev['added_work']==dict(res=7,jac=6,sol=12)
    t=0.
    for i,row in enumerate(outputs):
        if i:t+=.001
        assert int(row['frame'])==int(row['node_index'])==i
        assert float(row['serial_addition_s'])==t and float(row['mag_s'])==float(row['data_s'])
        assert math.isclose(float(row['listed_s']),i/1000,rel_tol=0.,abs_tol=3e-16)
        if not i:assert row['out_kind']=='initial' and float(row['data_s'])==0.
        elif i<=1029:
            assert row['out_kind']=='on_step' and row['out_line']==steps[i-1]['line']
            assert float(row['data_s'])==t
        else:
            assert row['out_kind']=='separate'
            assert int(steps[i-1]['line'])<int(row['out_line'])<int(steps[i]['line'])
            assert float(row['data_s'])==float(row['listed_s'])>t
    assert 1.2-t==ev['final_list_minus_serial_addition_s'] and float(outputs[-1]['data_s'])==1.2
    pics=0
    for md in [*ROOT.glob('*.md'),*HERE.glob('*.md')]:
        for href in re.findall(r'\]\(([^)\s]+)\)',md.read_text(encoding='utf-8-sig')):
            if href.startswith(('https://','http://','#')):continue
            target=(md.parent/href.split('#')[0]).resolve()
            assert target.is_relative_to(ROOT) and target.exists(),(md.name,href)
            if target.suffix=='.png':
                h=target.read_bytes()[:24]
                assert h[:8]==b'\x89PNG\r\n\x1a\n' and min(struct.unpack('>II',h[16:]))>250
                pics+=1
    assert pics>=5
    print('PASS | 7 input records, 1 launch, 1201 internal steps, 0 candidates, 6 unstarted')
    print('PASS | recovered the original rejection, time split, frozen code fingerprints, summary blanks and image links')
if __name__=='__main__':check()
