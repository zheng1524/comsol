"""Forensic readout for the stopped B0 only. Never runs COMSOL or changes eligibility.
Supply the existing local study root. The upstream 1200-step decision is mandatory.
Only timing, provenance and consistency evidence is released. No motion scores.
"""
from pathlib import Path
import csv, json, hashlib, re, zipfile, xml.etree.ElementTree as ET
import numpy as np
from timing import NFRAMES, NSTEPS, rig_id
from stability import policy_id
from screen_batch import CODES, check_inputs, bind, read
from build import validate_lattice, sha
from evidence_steps import parse, write
from verify_points import verify, basis

def digest(p):
    h=hashlib.sha256()
    with p.open('rb') as f:
        for block in iter(lambda:f.read(1024*1024),b''):h.update(block)
    return h.hexdigest()

def dump(p,v):
    p.write_text(json.dumps(v,ensure_ascii=False,indent=2,allow_nan=False)+'\n',encoding='utf8')

def model_times(path):
    with zipfile.ZipFile(path) as z:
        tree=ET.fromstring(z.read('dmodel.xml'))
    select=('tlist','tstepsbdf','timestepbdf','dtech','maxiter','rtol','atolglobal',
            'endtimeinterpolation','tout','tstepsstore')
    props={k:[] for k in select}
    lists=[]
    for e in tree.iter('propertyValue'):
        name=e.get('name','').removeprefix('p:')
        if name in props:props[name].append(e.get('value'))
        if name=='tlist':
            headers,*values=e.get('valueMatrix').split(',')
            assert headers=='1|1201'
            lists.append(np.array([float(x.strip("'")) for x in values]))
    assert props['tlist']==['range(0,0.001,1.200)']*2 and len(lists)==2
    assert props['tstepsbdf']==['manual'] and props['timestepbdf']==['0.001']
    assert props['dtech']==['hnlin'] and props['maxiter']==['48']
    assert props['rtol']==['1.0E-6'] and props['atolglobal']==['1e-9']
    assert not props['endtimeinterpolation']
    np.testing.assert_array_equal(lists[0],lists[1])
    np.testing.assert_allclose(lists[0],np.arange(1201)/1000,rtol=0,atol=3e-16)
    return props,lists[0]

def inspect_existing(local,out):
    assert __debug__ and (NFRAMES,NSTEPS)==(1201,1200)
    plan=read(local/'plan.json')
    assert read(local/'plan.sha.json')['sha256']==digest(local/'plan.json')
    assert plan['signature']['inputs']==digest(local/'prepared/inputs.json')
    assert plan['signature']['fixture_id']==rig_id() and read(local/'policy.json')['id']==policy_id()
    assert plan['order']==list(CODES) and plan['cores']==8 and plan['newton']=='hnlin'
    assert [p.parent.name for p in (local/'runs').glob('*/reserved.json')]==['B0']
    assert all(not (local/'runs'/x).exists() for x in CODES[1:])
    run=local/'runs'/'B0'
    status=read(run/'status.json');proc=read(run/'process.json')
    token=read(run/'reserved.json');obs=read(local/'monitor/B0/progress.json')
    assert status['state']=='STOPPED' and status['phase']=='audit'
    assert obs['stage']=='STOPPED' and obs['exit_code']==1 and obs['cores']==[8]
    assert not any((run/p).exists() for p in ('isolated.json','offline_correction.json','hold_review.json','motion.json'))
    m=bind(run,plan,check_inputs(local)['B0'])
    assert m['sha_java']==token['sha_java'] and (run/'Robot17.class').exists()
    model=run/'run_Robot.mph'
    props,listing=model_times(model)
    java=(run/'Robot17.java').read_text(encoding='utf8')
    assert 'endtimeinterpolation' not in java and 'getPVals()' in java
    assert all(java.count(s)==1 for s in ('"tstepsbdf","manual"','"timestepbdf",dt','"bdforder","2"',
                   'range(0,0.001,','"dtech","hnlin"','"maxiter",48','.runAll();'))
    buf=(run/'batch.log').read_bytes()
    assert proc['rc']==0 and proc['log_sha']==hashlib.sha256(buf).hexdigest()
    step,accepted=parse(buf,NSTEPS)
    assert step==read(run/'steps.json')==read(run/'step_issue.json')
    assert not step['ok'] and step['needs_offline_review']
    assert step['first_issue']['kind']=='incomplete_or_extra_step_count'
    assert not any(step['first_'+key] for key in ('retiming','nlfail','tfail'))
    assert len(accepted)==1201 and all(r['step']==k and abs(r['t_ms']-k)<1e-6 and
          r['dt_ms']==1 and r['tfail']==r['nlfail']==0 for k,r in enumerate(accepted,1))
    diffs={k:accepted[-1][k]-accepted[-2][k] for k in ('res','jac','sol')}
    assert diffs=={'res':7,'jac':6,'sol':12}
    lines=buf.splitlines()
    marked=[l.split()[1].decode() for l in lines if l.startswith((b'M17 START ',b'M17 SOLVED ',b'M17 DONE '))]
    assert marked==['START','SOLVED','DONE']
    def records(key):
        tag=b'M17 '+key.encode()+b' '
        return [l[len(tag):] for l in lines if l.startswith(tag)]
    def matrix(key):
        return np.stack([np.fromstring(v,sep=' ') for v in records(key)])
    assert records('START')==[b'0.001 1.200'] and len(records('VERSION'))==1 and b'6.1' in records('VERSION')[0]
    clock={k:float(records(k)[0]) for k in ('CHECK_S','SOLVE_S','SOLVED','DONE')}
    assert clock['SOLVE_S']==obs['solve_s']
    t,mag,raw=[matrix(k) for k in ('DATA','MAG','NODE')]
    with np.load(run/'audit_mesh.npz',allow_pickle=False) as f:g=dict(f)
    validate_lattice(g)
    assert sha(g['tb'])==m['sha_table'] and bool(g['static_ok'])
    assert records('MESH')==[f"{len(g['x'])} {len(g['e'])}".encode()]
    assert (t.shape,mag.shape,raw.shape)==((1201,22),(1201,14),(1201,1+3*len(g['x'])))
    assert all(np.isfinite(x).all() for x in (t,mag,raw))
    np.testing.assert_array_equal(t[:,0],mag[:,0])
    np.testing.assert_array_equal(raw[:,0],np.arange(1201))
    np.testing.assert_allclose(t[:,0],np.arange(1201)/1000,rtol=0,atol=1e-8)
    assert np.max(abs(mag[:,-1]))<1.e-18 and np.max(abs(mag[:301,7:13]))>0
    tab=matrix('IMPORT');assert tab.shape==(10,3)
    np.testing.assert_array_equal(tab[:,0],np.arange(10))
    np.testing.assert_allclose(tab[:,1],g['tb'].sum(0),rtol=1.e-10,atol=1.e-9)
    assert abs(tab[:,2]).max()<1e-11
    np.testing.assert_allclose(matrix('INPUTM'),np.column_stack(([1,2],np.deg2rad(m['angles_deg']),g['M'])),rtol=1e-12,atol=1e-10)
    volumes=g['gauss'].reshape(-1,10)[:,1:3].sum(0)*basis()[2].prod()/8
    assert abs(t[:,1]*1e6-g['mass'].sum()).max()<.01 and abs(t[:,16:18]*1e9-volumes).max()<.001
    moments=(volumes[:,None]*g['M']*1e-9).ravel()
    np.testing.assert_allclose(t[:,18:22],np.tile(moments,(1201,1)),rtol=1.e-6,atol=1.e-9)
    # This checks agreement across the three exports, not the accepted-step rule.
    core=verify(g,raw,t,mag,m['cfg'])
    u=raw[:,1:].reshape(1201,3,-1).transpose(0,2,1)*1e-6
    cm_err=(g['mass']/g['mass'].sum())@(g['x']+u)-t[:,2:5]*1000/t[:,1,None]
    checks=dict(mesh_nodes=len(g['x']),hex_elements=len(g['e']),material_columns=len(tab),
          max_import_error=float(abs(tab[:,2]).max()),core_ids_and_moments=True,
          max_mass_diff_mg=float(abs(t[:,1]*1e6-g['mass'].sum()).max()),
          max_core_volume_diff_mm3=float(abs(t[:,16:18]*1e9-volumes).max()),
          max_abs_centroid_error_mm=float(abs(cm_err).max()),
          max_abs_summed_core_force_difference_N=float(abs(core[:,1:4]+core[:,4:7]-mag[:,1:4]).max()),
          q1_nodes_and_deformed_field_consistent=True,induced_battery_checked=True)
    # Record out markers separately; never count a dash row as a solver step.
    by_time={}
    for idx,l in enumerate(lines[:accepted[-1]['line']],1):
        if idx<=step['evidence']['first_header']['line']:continue
        xy=l.split()
        if b'out' not in xy:continue
        assert xy[0]==b'-' or xy[0].isdigit()
        stamp=float(xy[1])*1000;ms=round(stamp)
        assert abs(stamp-ms)<1.e-6 and ms not in by_time
        if xy[0]!=b'-':assert ms==int(xy[0])
        by_time[ms]=(idx,'separate' if xy[0]==b'-' else 'on_step')
    assert sorted(by_time)==list(range(1201))
    accumulated=np.cumsum(np.r_[0.,np.full(1200,.001)])
    assert all(by_time[i][1]=='on_step' for i in range(1,1030))
    assert all(by_time[i][1]=='separate' and accepted[i-1]['line']<by_time[i][0]<accepted[i]['line'] for i in range(1030,1201))
    np.testing.assert_array_equal(t[:1030,0],accumulated[:1030])
    np.testing.assert_array_equal(t[1030:,0],listing[1030:])
    assert np.all(listing[1030:]>accumulated[1030:])
    outputs=[]
    for i in range(1201):
        line,kind=by_time[i]
        outputs.append(dict(frame=i,step_line=accepted[i-1]['line'] if i else None,
                        out_line=line,out_kind='initial' if not i else kind,
                        data_s=float(t[i,0]),mag_s=float(mag[i,0]),node_index=int(raw[i,0]),
                        listed_s=float(listing[i]),serial_addition_s=float(accumulated[i]),
                        listed_minus_added_fs=float((listing[i]-accumulated[i])*1.e15),
                        equals_list=int(t[i,0]==listing[i]),equals_added=int(t[i,0]==accumulated[i])))
    delta=float(listing[-1]-accumulated[-1])
    out.mkdir(parents=True,exist_ok=True)
    write(out/'B0_steps.csv',accepted)
    write(out/'B0_output_index.csv',outputs)
    dump(out/'B0_step_issue.json',step)
    evidence=dict(code='B0',status=status['state'],phase=status['phase'],reason=step['first_issue']['kind'],
            sha_log=proc['log_sha'],sha_model=digest(model),manifest=m,version='6.1.0.252',explicit_saved_properties=props,
            start_count=1,solved_count=1,done_count=1,accepted_steps=len(accepted),expected_steps=NSTEPS,
            first_extra=accepted[-1],added_work=diffs,frames={'DATA':len(t),'MAG':len(mag),'NODE':len(raw)},
            output_consistency_only=checks,order1_steps=[r['step'] for r in accepted if r['order']==1],
            out_on_same_row_count=1029,first_separate_after_zero_ms=1030,separate_output_count_after_zero=171,
            last_on_step=outputs[1029],first_separate=outputs[1030],final=outputs[1200],
            final_list_minus_serial_addition_s=delta,
            serial_addition_is_diagnostic_only=True,motion_audit=False,rankable=False)
    dump(out/'B0_endpoint.json',evidence)
    stage=dict(compiler_observed=any(v.startswith('comsolcompile') for v in obs['pids'].values()),
         actual_cores=obs['cores'],batch_returncode=proc['rc'],audit_returncode=obs['exit_code'],
         until_reservation_s=token['start']-obs['epoch'],batch_s=proc['seconds'],solver_call_s=clock['SOLVE_S'],
         internal_setup_s=clock['SOLVED']-clock['SOLVE_S'],internal_export_s=clock['DONE']-clock['SOLVED'],
         total_observed_s=obs['elapsed_s'],peak_batch_mib=obs['peak_mib'],peak_tree_mib=obs['peak_tree_mib'],
         before_free_gib=obs['free_gib'],monitor_cpu_s=obs['cpu_s'],estimated_remaining_s=None)
    dump(out/'B0_timing.json',stage)
    ledger=[]
    for c in CODES:
        row=dict(code=c,state='STOPPED' if c=='B0' else 'UNSTARTED',launches=int(c=='B0'),
            cause='extra_internal_step' if c=='B0' else 'shared_time_settings_frozen',
            began=obs['started'] if c=='B0' else None,ended=obs['finished'] if c=='B0' else None,
            **{k:(v if c=='B0' else None) for k,v in stage.items()})
        ledger.append(row)
    write(out/'ledger.csv',ledger)
    print('STOPPED',len(accepted),'steps /',len(t),'frames, extra work',diffs)
    print('Checks on exports only',checks)
    print('Time difference',delta,'s. No score or successor.')
    return evidence

if __name__=='__main__':
    import argparse
    p=argparse.ArgumentParser()
    p.add_argument('--local',type=Path,required=True)
    args=p.parse_args()
    inspect_existing(args.local,args.local/'forensics')
