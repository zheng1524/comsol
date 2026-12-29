"""Offline synthetic checks. No COMSOL or experimental data required."""
import tempfile,csv
from sphere import *
from build import spec,build,geometry
from audit_run import audit,read_log
from verify_points import sample
from magnetic_work import states,work_increment
from compare_fixed import compare
from timing import NSTEPS,NFRAMES,DT_MS,SAMPLE_MS
def test():
    cfg=spec()
    g,_=geometry()
    m=b1()
    v=m['vol_mm3'].sum(0)[:2]*1e-9
    s=static_b1()
    d=compare(g,geometry()[1])
    np.testing.assert_allclose([d['direct_amp_mNm'],d['grad_amp_mNm'],d['Fx0_pct_mg']], [.74064,1.00714,8.93449],atol=.0001)
    w=m['mass_kg']*9.81
    template=np.zeros(22);template[1]=m['mass_kg'];template[2:5]=template[1]*m['cm_mm']*.001;template[16:18]=v
    # Pure translation, rigid rotation, isotropic stretch at fixed source phase.
    old=np.zeros_like(g['x']);x=g['x']-m['cm_mm']
    ang=.012;sn=np.sin(ang);cs=np.cos(ang)
    R=np.array([[cs,-sn,0],[sn,cs,0],[0,0,1.]])
    tests=[old+[.25,0,0],x@R.T-x,.02*x]
    for k,u in enumerate(tests):
        raw=np.array([np.r_[i,du.T.ravel()*1e6] for i,du in enumerate([old,u])])
        a,b=[z[0] for z in states(g,raw,[template,template],cfg)]
        inc=work_increment(a,b)
        np.testing.assert_allclose(inc[:,4],0,atol=1e-9)
        if k==0:
            np.testing.assert_allclose(inc[:,:2],0,atol=1e-9)
            np.testing.assert_allclose(inc[:,2],inc[:,3],rtol=1e-4)
        if k==1:
            np.testing.assert_allclose(inc[:,1],0,atol=1e-9)
            assert np.max(abs(inc[:,0]))>1
        if k==2:
            np.testing.assert_allclose(inc[:,0],0,atol=1e-9)
            assert np.max(abs(inc[:,1]))>1
    with tempfile.TemporaryDirectory() as d:
        out=Path(d)/'fake'
        build(out,cfg)
        with (out/'batch.log').open('w') as f:
            print('Step Time Stepsize Res Jac Sol Order Tfail NLfail LinErr LinRes',file=f)
            for j in range(1,NSTEPS+1):print(j,j*.001,.001,1,1,1,2,0,0,0,0,file=f)
            stub=' 0'*(3*len(g['x']))
            for j in range(NFRAMES):
                t=.001*j;u=drive(t)
                obs=evaluate(s,np.arctan2(u[1],-u[0]))
                d0=template.copy();d0[0]=t;d0[7]=w-obs['F'][1]-obs['F_bat'][1]
                print('M17 DATA',*d0,file=f)
                print('M17 NODE '+str(j)+stub,file=f)
                print('M17 MAG',t,*obs['F'],*obs['F_bat'],*(obs['B']*v[:,None]).ravel(),0,file=f)
            print('M17 SOLVED 1\nM17 DONE 1',file=f)
        from contextlib import redirect_stdout
        import io
        with redirect_stdout(io.StringIO()):report=audit(out)
        assert abs(report['S6_mm'])<1e-12 and abs(report['balance_error'])<1e-10
        tab=list(csv.DictReader((out/'work_by_cycle.csv').open(encoding='utf-8-sig')))
        assert len(tab)==24
        for col in ('rotate_activity_uJ','stretch_activity_uJ','gradient_activity_uJ'):
            assert abs(float(tab[-1][col]))<1.e-7
        np.testing.assert_allclose([float(tab[-1][k]) for k in ('direct_rms_mNm','gradient_rms_mNm')], np.array([.74064,1.00714])/np.sqrt(2),atol=.001)
        # Deliberately corrupt a single time step to check that it is rejected.
        f=out/'batch.log'
        f.write_text(f.read_text().replace('551 0.551 0.001','551 0.55025 0.00025'))
        try:read_log(out)
        except ValueError as e:
            if 'retiming' not in str(e):raise
        else:raise AssertionError('retimed step accepted')
        assert (out/'step_issue.json').is_file()
    print('PASS: setting, translation, rotation, stretch, 1201-frame stationary synthetic log, no spurious work, retiming rejection. No COMSOL solve.')
if __name__=='__main__':test()
