"""Offline end-to-end check, including one real geometry with a synthetic zero displacement trace.
No dynamics, no COMSOL process. All logs are temporary and have no research value.
"""
from prepare import ROOT
from build import geometry, build, spec
from audit_run import audit
from summarize import report
from verify_points import basis,sample
from timing import NSTEPS,NFRAMES
from pathlib import Path
import tempfile,json,numpy as np,contextlib,io
def test(base):
    code='G0';p=base/code
    files=[p/'input.npz',p/'mapping.json']
    g,r=geometry(*files);cfg=spec()
    with tempfile.TemporaryDirectory() as tmp:
        w=Path(tmp)/'runs'/code
        build(w,cfg,*files,newton='hnlin')
        v=g['gauss'][:,:,:5].sum((0,1))*np.prod(basis()[2])/8*1e-9
        a=np.zeros(22);a[1]=g['mass'].sum()*1e-6;a[2:5]=(g['mass']@g['x'])*1e-9
        a[5:7]=v[1:3]@g['M'];a[12:14]=v[3:5];a[16:18]=v[1:3];a[18:22]=(v[1:3,None]*g['M']).ravel()
        with (w/'batch.log').open('w') as f:
            print('M17 VERSION 6.1.0.0',file=f)
            print('M17 MESH',len(g['x']),len(g['e']),file=f)
            for i,vv in enumerate(g['tb'].sum(0)):print('M17 IMPORT',i,vv,0,file=f)
            for i in range(2):print('M17 INPUTM',i+1,np.deg2rad(r['angles_deg'][i]),*g['M'][i],file=f)
            print('M17 START 0.001 1.2',file=f)
            print('Step Time Stepsize Res Jac Sol Order Tfail NLfail LinErr LinRes',file=f)
            for j in range(1,NSTEPS+1):print(j,j*.001,.001,1,1,1,2,0,0,0,0,file=f)
            print('M17 SOLVED 1',file=f)
            stub=' 0'*(3*len(g['x']))
            for j in range(NFRAMES):
                a[0]=.001*j;z=sample(g,0.,a[0],cfg)
                a[7]=a[1]*9.81-z[1]-z[4];a[8]=a[7]/2;a[9]=a[7]*.05
                print('M17 DATA',*a,file=f)
                print('M17 NODE '+str(j)+stub,file=f)
                print('M17 MAG',a[0],*z,0,file=f)
            print('M17 DONE 1',file=f)
        with contextlib.redirect_stdout(io.StringIO()):audit(w)
        from phase_views import extract
        from plot_screen import plot
        from prepare import file_sha
        (w/'status.json').write_text(json.dumps(dict(state='AUDITED',log_sha=file_sha(w/'batch.log'))))
        rows=report(w.parent,Path(tmp)/'report')
        plot(Path(tmp)/'report',w.parent)
        extract(w,Path(tmp)/'report')
        assert all((Path(tmp)/'report'/n).is_file() for n in ['motion.png','G0_phases.png','G0_ends.csv','events.csv','sensitivity.csv'])
        assert rows[code]['state']=='AUDITED' and rows[code]['status']=='not_eligible',rows[code]
        assert rows[code]['S6_mm']==0 and 'net' in rows[code]['failed'].split(','),rows[code]
        assert sum(r['state']=='MISSING' for r in rows.values())==6
        (w/'status.json').write_text(json.dumps(dict(state='STOPPED')))
        rows=report(w.parent,Path(tmp)/'report')
        assert 'S6_mm' not in rows[code]
        print('PASS G0 real input + 1201 synthetic frames, all physics screens, zero score retained, six missing, STOPPED excluded.')
if __name__=='__main__':test(ROOT/'local'/'prepared')
