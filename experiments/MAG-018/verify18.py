"""Read-only evidence audit. Algebra checks do not use a dynamics model."""
from base18 import *
from workflow18 import RULE, INDEX, MET, PLAN, DES, solution, rec, direction, vector, compare, integrals,window,kind
from bend18 import residual
from PIL import Image
import imageio_ffmpeg as ff
def checks():
    from observe18 import validate_substeps
    def series():
        # Distinct accepted steps can share one five-significant-digit label.
        d=np.r_[np.ones(1000),.015625,.015625,.0625,.25,1.]
        c=np.cumsum(d);nf=np.cumsum(-np.log(d)/np.log(4)).astype(int)
        return [dict(step=i+1,t_ms=round(t,1),dt_ms=float(d[i]),tfail=0,nlfail=int(nf[i])) for i,t in enumerate(c)]
    assert validate_substeps(series(),1001)
    for key,value in [('step',1001),('t_ms',1000.1),('dt_ms',.0625),('nlfail',7),('tfail',1)]:
        trial=series();trial[1001][key]=value
        assert not validate_substeps(trial,1001)
    assert not validate_substeps(series()[:-1],1001)
    # Pure rotation and translation of four landmarks must not be counted as bending.
    pts=np.vstack([np.zeros(3),np.eye(3)])
    R=np.eye(3);R[0,0]=R[2,2]=0;R[0,2]=-1;R[2,0]=1
    u=np.array([np.zeros_like(pts),pts@R.T-pts+[0,2,5]])
    np.testing.assert_allclose(residual(u,pts,np.ones(4)/4,0),0,atol=1.e-11)
    # Analytical coordinate transforms. A body aligned with global Z is walking
    # forward in its local frame; a true lateral displacement has the opposite result.
    line=np.zeros((11,3));line[:,2]=np.linspace(0,1,11)
    for rot,answer in [(np.eye(3),'lateral'),(R,'turning')]:
        yaw,roll,pitch,b=integrals(line,np.repeat(rot[None],len(line),axis=0))
        s=window(b,yaw,5,0,2)
        assert kind(s,dict(fail=[]))==answer
        if answer=='turning':np.testing.assert_allclose([s['bx'],s['bz']],[.5,0],atol=1.e-10)
    line[:,2]=np.sin(np.linspace(0,4*np.pi,11))
    yaw,roll,pitch,b=integrals(line,np.repeat(np.eye(3)[None],len(line),axis=0))
    assert kind(window(b,yaw,5,0,2),dict(fail=[]))=='oscillation'
    # Symmetry of the two analytical search directions for well-separated rows.
    J=np.array([[1.,0.,0.,0.,0.],[.12,1.,.1,0.,0.]])
    v=np.array([4.,2.])
    for k in [0,1]:
        w=direction(J,v,k,1.,.62)
        np.testing.assert_allclose(np.linalg.norm(w),1.,atol=1.e-8)
        assert (J@w)[k]>0 and (J@w)[1-k]<0
    if (OUT/'checkpoint.json').is_file():
        c=read(OUT/'checkpoint.json')
        assert len(c['physical_only'])==11 and len(c['forward_mean'])==6 and not c['positive_and_pass']
        q=rec('H11')
        assert q['solved'] and q['observed_steps']==1444 and q['recovery']['substeps']==4 and not q['strict_internal_steps']
        assert q['recovery']['exact_final_ms']==1441 and q['recovery']['max_display_error_ms']<=.05000001
        assert q['fail']==rec('H14')['fail']==['impact']
        data=rows(OUT/'geometry_calibration.csv')
        assert len(data)==30 and len(set((v['mode'],v['sign'],v['radius_um']) for v in data))==30
        assert all(v['feasible']=='True' for v in data) and sum(float(v['fraction'])==1. for v in data)==24
        assert all(float(v['fraction'])==1. for v in data if float(v['radius_um'])<=12)
        z=read(OUT/'reference_017B.json')
        np.testing.assert_allclose(z['shape_gain'],np.mean(z['cycle_gains']),rtol=0,atol=1.e-9)
        assert abs(z['geometry']['rms_um']-14.43843)<.0001 and min(z['cycle_gains'])>0
        print('pass: 017B control, H11 rounding, impact rejections and geometry sweep')
    print('pass: rigid invariance, body coordinates, turning, oscillation and active correction')
def files():
    active=sorted(p.stem for p in MET.glob('*.json'))
    solved=0
    lock=read(OUT/'lock.json') if (OUT/'lock.json').exists() else {}
    if (BASE/'axis18.json').is_file():
        from axis_eval18 import load_axis,by_place,cross,tag,A
        data=load_axis(verify=True)
        centerlines=[n for n in data if tag(n)]
        assert len(centerlines)<=A['search_cap']
        assert not set(A['old']['abandoned']) & set(active)
        if lock:
            assert lock['base'] in centerlines and lock['ref']=='V01'
            assert lock['rig']==rec(lock['base'])['rig']==rec('V01')['rig']
            v=data[lock['base']]
            g=cross(by_place(data),(v['x'],v['h']))
            assert g['complete'] and v['physical'] and lock['rig']['z']==0
            assert g['neighbors']==lock['transfer']['low_cross']['neighbors']
        new=[read(INDEX/(n+'.json'))['spec'] for n in active if n not in read(OUT/'pause_0935.json')['completed']]
        assert all(a['rig']['z']==0 and a['rig']['T']==A['T'] and a['root']==A['root'] for a in new)
        assert sum(a['level']=='H' for a in new)<=A['high_cap']
        assert sum(a['level']=='L' and not tag(a['name']) for a in new)<=A['branch_cap']
        print('pass: centerline source, paired parent, launch allocation and saved pause')
    for n in active:
        m=rec(n);native=read(INDEX/(n+'.json'));spec=native['spec']
        assert m['timing']['java_sha']==native['java_sha'] and m['rig']==spec['rig']
        assert spec['level']==m['level'] and spec['root']==m['root']
        assert list(native['meta']['grid'])==RULE['low' if m['level']=='L' else 'high'][:3]
        assert spec['hashes']==native['meta']['surface'] and abs(native['meta']['mass_mg']-17682.8)<.005
        if (PLAN/(n+'.json')).exists():
            plan=read(PLAN/(n+'.json'))
            if plan['role'] in ('joint','control','derivative','endpoint'):
                assert lock and (lock['pose'],lock['rig'],lock['root'])==(spec['pose'],spec['rig'],spec['root'])
                z=read(DES/(plan.get('match',n)+'.json'))
                assert z['hashes']==spec['hashes'] and z['geometry']['ok']
                assert z['total']['rms_um']<=RULE['limits']['root_rms_um'] and z['total']['peak_um']<=RULE['limits']['root_peak_um']
        if not m.get('solved'):continue
        if m.get('recovery',{}).get('method')=='quarter_cascade_counter_crosscheck' and m['level']=='H':
            from observe18 import validate_substeps
            r=read(OUT/'fine_review'/(n+'.json'))
            f=OUT/'fine_review'/(n+'.csv')
            assert r['steps_sha']==sha(f) and r['source']==m['timing']['log_sha'] and r['trajectory_sha']==m['trace_sha']
            entries=[dict(step=int(e['step']),t_ms=float(e['printed_ms']),dt_ms=float(e['dt_ms']),
                          tfail=int(e['tfail']),nlfail=int(e['nlfail'])) for e in rows(f)]
            assert len(entries)==m['observed_steps'] and not m['strict_internal_steps']
            proof=validate_substeps(entries,spec['end_ms'])
            assert proof and all(m['recovery'][k]==v for k,v in proof.items())
            assert all(nout==spec['end_ms']+1 for nout in r['counts'].values())
            print('pass: retimed full reference',n,len(entries),proof['exact_final_ms'])
        f=OUT/'traces'/(n+'.csv')
        assert sha(f)==m['trace_sha']
        t=np.genfromtxt(f,delimiter=',',names=True)
        np.testing.assert_array_equal(t['ms'],np.arange(spec['end_ms']+1))
        T=spec['rig']['T']
        for lab,lo,hi in [('early',2*T,4*T),('full',2*T,len(t)-1),('score',2*T if m['level']=='L' else 4*T,len(t)-1)]:
            a=m[lab]
            d=np.array([np.diff(t[key][lo:hi+1:T]) for key in ['X','Z','bx','bz']]).T
            np.testing.assert_allclose(d,a['cycles'],atol=2.e-8,rtol=0)
            np.testing.assert_allclose(d.mean(0),[a[key] for key in ['X','Z','bx','bz']],atol=2.e-8)
        assert abs(t['N_by_W'][2*T:].max()-m['peak'])<1.e-7
        if (OUT/'deformation'/(n+'.json')).exists():
            b=read(OUT/'deformation'/(n+'.json'))
            assert b['sha']==sha(OUT/'deformation'/(n+'.csv')) and b['source']==m['timing']['log_sha']
            np.testing.assert_allclose([[c['body_X'],c['body_Z']] for c in b['cycles']],np.array(m['full']['cycles'])[:,2:],atol=2.e-8)
        solved+=1
    print('pass: COMSOL input identities, times, signed cycles, reaction and deformation data',solved,'of',len(active))
    for p in PIC.glob('*.svg'):
        assert '<image' not in p.read_text(encoding='utf8')
        with Image.open(p.with_suffix('.png')) as im:
            assert im.size==(4080,2520)
            im.verify()
        assert p.with_suffix('.pdf').stat().st_size>10000
    print('pass: PNG, PDF, vector-only SVG',len(list(PIC.glob('*.svg'))))
    for a in (BASE/'animation').glob('*.json'):
        q=read(a);movie=a.with_suffix('.mp4')
        assert sha(movie)==q['video_sha']
        assert ff.count_frames_and_secs(str(movie))[0]==len(q['ms'])
        if 'preview_sha' in q:
            preview=movie.with_suffix('.gif')
            assert sha(preview)==q['preview_sha']
            with Image.open(preview) as g:
                assert g.n_frames==len(q['ms'][::q['preview_stride']])
                g.seek(g.n_frames-1);g.load()
        for n,f,t in zip(q['cases'],q['data'],q['traces']):
            assert f==sha(a.parent/(n+'.npz')) and t==sha(OUT/'traces'/(n+'.csv'))
            z=load(a.parent/(n+'.npz'));np.testing.assert_array_equal(z['t'],q['ms'])
            xy=np.genfromtxt(OUT/'traces'/(n+'.csv'),delimiter=',',names=True)[z['t']]
            np.testing.assert_allclose(z['cm'],np.stack([xy[k] for k in 'XYZ'],axis=1),atol=1.e-8)
        print('pass: decoded',movie.name,len(q['ms']),'frames')
    if (OUT/'zup'/'endpoints_windows.csv').is_file():
        from zup_end18 import load_high
        data=load_high()
        cases=[p.n for p in data]
        spec=read(BASE/'animation'/'zup_endpoints_H.json')
        assert spec['cases']==cases and spec['xyz']==['X','-Z','Y']
        assert spec['ms']==list(range(360,1441,6))
        detail=rows(OUT/'zup'/'endpoints_cycles.csv')
        windows=rows(OUT/'zup'/'endpoints_windows.csv')
        assert len(detail)==18 and len(windows)==9
        for p in data:
            rr=[r for r in detail if r['case']==p.n]
            assert [int(r['cycle']) for r in rr]==list(range(1,7))
            for r,truth in zip(rr,p.summary):
                for key,val in truth.items():
                    if isinstance(val,(str,bool)):assert r[key]==str(val)
                    else:np.testing.assert_allclose(float(r[key]),val,rtol=0,atol=2e-8)
            ww=[r for r in windows if r['case']==p.n]
            assert [(r['first'],r['last']) for r in ww]==[('1','6'),('1','2'),('3','6')]
            for r,key in zip(ww,['full','early','score']):
                s=p.m[key]
                v=[float(r[k]) for k in ('X_net_mm','Y_net_mm','forward_sum_mm','left_sum_mm',
                    'yaw_change_deg','world_direction_deg','body_direction_deg')]
                np.testing.assert_allclose(v,[s['Sx'],-s['Sz'],s['bx']*s['periods'],-s['bz']*s['periods'],
                    -s['yaw_delta'],-s['world_angle'],-s['body_angle']],rtol=0,atol=2e-8)
        print('pass: Z-up COMSOL pairs, 18 cycles and 9 analysis windows')
if __name__=='__main__':
    assert __debug__
    checks();files()
