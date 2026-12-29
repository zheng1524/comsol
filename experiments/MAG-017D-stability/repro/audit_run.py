"""Read one COMSOL 6.1 Windows forward batch only. This is a field pilot, not design acceptance."""
from pathlib import Path
import json, argparse, hashlib
import numpy as np
from timing import (DT_MS, SAMPLE_MS, FRAMES_PER_CYCLE, START, LATE, LAST,
                    NFRAMES, NSTEPS, T, END_S)
STEP_S=DT_MS/1000
SAMPLE_S=SAMPLE_MS/1000
def check(cond,msg):
    if not cond:raise ValueError(msg)
def read_log(w):
    w=Path(w)
    meta=json.loads((w/'manifest.json').read_text('utf-8'))
    check(hashlib.sha256((w/'Robot17.java').read_bytes()).hexdigest()==meta['sha_java'],'changed Java')
    buf=(w/'batch.log').read_bytes()
    try:text=buf.decode('utf-8-sig').splitlines()
    except UnicodeDecodeError:text=buf.decode('gb18030',errors='replace').splitlines()
    def records(k):return [v[len(k)+5:] for v in text if v.startswith('M17 '+k+' ')]
    check(meta['cfg']['profile']=='parked','expected static preload followed by rotation')
    from step_audit import inspect_steps
    step=inspect_steps(text,expected=NSTEPS)
    (w/'steps.json').write_text(json.dumps(step,indent=2),encoding='utf-8')
    if not step['ok']:
        (w/'step_issue.json').write_text(json.dumps(step,indent=2),encoding='utf-8')
        raise ValueError('retiming/step failure '+step['reason'])
    check(len(records('DONE'))==1 and len(records('SOLVED'))==1,'missing or duplicate solver completion')
    t=np.stack([np.fromstring(x,sep=' ') for x in records('DATA')])
    check(t.shape==(NFRAMES,22) and np.isfinite(t).all(),'DATA shape or finite values')
    check(np.max(abs(t[:,0]-SAMPLE_S*np.arange(NFRAMES)))<1e-8,'output time')
    check(len(records('NODE'))==NFRAMES,'missing nodes')
    mag=np.stack([np.fromstring(x,sep=' ') for x in records('MAG')])
    check(mag.shape==(NFRAMES,14) and np.isfinite(mag).all(),'MAG data')
    check(np.max(abs(mag[:,0]-t[:,0]))<1e-8,'MAG time mismatch')
    check(np.max(abs(mag[:,-1]))<1e-18,'sphere overlap')
    # The field is on in the preload interval. Forces may vary as the body deforms.
    check(np.max(abs(mag[:START+1,7:13]))>0,'missing field during static preload')
    from verify_points import verify,basis
    from build import validate_lattice,sha
    from timing import environment,require_fixed,rig_id
    require_fixed(meta['cfg'])
    check(meta['fixture']==environment() and meta['fixture_id']==rig_id(),'different fixture')
    meshpath=w/'audit_mesh.npz'
    check(hashlib.sha256(meshpath.read_bytes()).hexdigest()==meta['sha_audit_mesh'],'changed audit mesh')
    with np.load(meshpath,allow_pickle=False) as f:g=dict(f)
    validate_lattice(g)
    check(sha(g['tb'])==meta['sha_table'],'material table mismatch')
    # Derive physical invariants from the reference mesh, not the drive settings.
    _,_,h=basis()
    volume_mm3=g['gauss'].reshape(-1,10)[:,1:3].sum(0)*np.prod(h)/8
    check(np.max(abs(t[:,1]*1e6-g['mass'].sum()))<.01,'mass')
    check(np.max(abs(t[:,16:18]*1e9-volume_mm3))<.001,'magnetic volumes')
    if meta['design']!='B1':
        import re
        check(len(records('VERSION'))==1 and re.search(r'(?<![0-9.])6[.]1(?![0-9])',records('VERSION')[0]),'expected COMSOL 6.1')
        check(len(records('START'))==1,'solver launches')
        np.testing.assert_allclose(np.fromstring(records('START')[0],sep=' '),[STEP_S,END_S],atol=1.e-12,rtol=0)
        check(records('MESH')==[f"{len(g['x'])} {len(g['e'])}"],'mesh size mismatch')
        tab=np.stack([np.fromstring(q,sep=' ') for q in records('IMPORT')])
        check(tab.shape==(10,3) and np.isfinite(tab).all(),'import data')
        np.testing.assert_array_equal(tab[:,0],np.arange(10))
        np.testing.assert_allclose(tab[:,1],g['tb'].sum(0),rtol=1e-10,atol=1e-9)
        check(np.max(abs(tab[:,2]))<1e-11,'material data altered during import')
        a=np.stack([np.fromstring(s,sep=' ') for s in records('INPUTM')])
        np.testing.assert_allclose(a,np.column_stack(([1,2],np.deg2rad(meta['angles_deg']),g['M'])),rtol=1e-12,atol=1e-10)
        moments=(volume_mm3[:,None]*g['M']*1e-9).ravel()
        np.testing.assert_allclose(t[:,18:22],np.tile(moments,(NFRAMES,1)),rtol=1e-6,atol=1e-9)
    raw=np.stack([np.fromstring(x,sep=' ') for x in records('NODE')])
    per_core=verify(g,raw,t,mag,meta['cfg'])
    if per_core is not None:
        np.savetxt(w/'core_forces.csv',per_core,delimiter=',',comments='',header='t_s,F1x_N,F1y_N,F1z_N,F2x_N,F2y_N,F2z_N')
    from magnetic_work import compute
    compute(w,g,raw,t,mag,meta['cfg'])
    if meta['design']!='B1':
        from motion_screen import screen
        motion=screen(g,raw,t,mag)
        (w/'motion.json').write_text(json.dumps(motion,indent=2,allow_nan=False),encoding='utf-8')
    return t,mag,meta
def metrics(t,mag):
    cm=t[:,2:5]/t[:,1,None]*1000
    d=np.diff(cm[START:LAST+1:FRAMES_PER_CYCLE,0])
    check(len(d)==6,'expected six complete driven periods')
    m=t[:,1].mean()
    fy=mag[:,2]+mag[:,5];fx=mag[:,1]+mag[:,4]
    def mean(x):
        return float(((x[LATE:LAST]+x[LATE+1:LAST+1])/2).mean())
    support=mean(t[:,7])/(m*9.81)
    duration=(LAST-LATE)*SAMPLE_S
    check(abs(duration-4*T)<1e-10,'late window must span four periods')
    expected=1+(t[LAST,15]-t[LATE,15])/(m*duration*9.81)-mean(fy)/(m*9.81)
    s=dict(preload_dx_mm=float(cm[START,0]-cm[0,0]),
        last_preload_30ms_dx_mm=float(cm[START,0]-cm[START-int(round(30/SAMPLE_MS)),0]),
        preload_vx_last3ms_mm_s=float((cm[START,0]-cm[START-3,0])/.003),
        preload_end_N_mg=float(t[START,7]/(m*9.81)),preload_end_Fx_mN=float(fx[START]*1000),
        preload_end_Fy_mN=float(fy[START]*1000),S6_mm=float(cm[LAST,0]-cm[START,0]),
        cycles_mm=d.tolist(),peak_abs_magnetic_Fy_N=float(abs(fy).max()),
        max_lateral_mm=float(abs(cm[START:,2]-cm[START,2]).max()),support_over_weight=support,
        predicted_support_over_weight=float(expected),balance_error=float(support-expected),
        support_interval_ok=bool(.8<support<1.2 and .8<expected<1.2),
        last4_forward=bool((d[2:]>0).all()),only_diagnostic=True)
    return s,np.column_stack([t[:,0],cm,t[:,7],fx,fy,mag[:,7:10]/t[:,16,None]*1000,mag[:,10:13]/t[:,17,None]*1000])
def audit(w):
    w=Path(w);t,mag,meta=read_log(w)
    s,arr=metrics(t,mag)
    s.update(cfg=meta['cfg'],canonical_table=meta['canonical'],fixture_id=meta['fixture_id'],design=meta['design'],key=meta['key'])
    (w/'field_diagnostics.json').write_text(json.dumps(s,indent=2),encoding='utf-8')
    np.savetxt(w/'trace.csv',arr,delimiter=',',comments='',header='t_s,X_mm,Y_mm,Z_mm,contact_N,magFx_N,magFy_N,B1x_mT,B1y_mT,B1z_mT,B2x_mT,B2y_mT,B2z_mT')
    print(json.dumps(s,indent=2))
    return s
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('run_folder');audit(p.parse_args().run_folder)
