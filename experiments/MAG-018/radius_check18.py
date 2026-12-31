"""Geometry-only calibration. Read the 017B matched COMSOL trial, no new solves."""
from morph18 import *
import io,subprocess
COMMIT=read(BASE/'protocol.json')['baseline']
def source(rel):
    data=subprocess.check_output(['git','show',COMMIT+':experiments/'+rel],cwd=ARCH.parent)
    if rel.endswith('.npz'):
        with np.load(io.BytesIO(data)) as z:return {k:z[k] for k in z.files}
    if rel.endswith('.csv'):return list(csv.DictReader(io.StringIO(data.decode('utf-8-sig'))))
    return json.loads(data)
def historical():
    def b(key):return source('MAG-017B/study/'+key)
    seed=b('seeds.json')['R']
    assert source('MAG-017B/config.json')['geometry_pitch_mm']==sh.H==.5
    assert np.array_equal(sh.LO,[-1.,-1.,-13.]) and np.array_equal(sh.HI,[101.,19.,13.])
    a=source('MAG-017A/preserved/inputs/'+seed['row']['id']+'.npz')['a'].copy(order='C')
    assert a.shape==(3,*sh.SH)
    for i in range(5):
        label='R'+str(i)
        meta=b('design/'+label+'.json')
        if i:
            patch=b('patches/'+label+'.npz')
            a.ravel()[patch['idx']]=patch['values']
        assert meta['hashes']==[hasharray(x) for x in a]
        if i==3:old=a.copy();parent=meta
    match=b('design/R4s.json')
    assert match['hashes']==meta['hashes'] and match['pose']['angles']==parent['pose']['angles']
    assert match['pose']['Q']==parent['pose']['Q'] and match['pose']['tilt_deg']==parent['pose']['tilt_deg']
    trials={q['quantity']:q for q in b('contribution.csv')}
    ids=['R3a8','R4sv','R4v']
    d=np.array([float(trials[n]['D_mm_per_cycle']) for n in ids])
    cy=np.array([[float(trials[n][f'cycle{j}_mm']) for j in range(5,9)] for n in ids])
    np.testing.assert_allclose(cy.mean(1),d,rtol=0,atol=1.e-9)
    obj=dict(source=COMMIT,same_angles=match['pose']['angles'],parent_hash=parent['hashes'],child_hash=meta['hashes'],
        ids=ids,D=d,shape_gain=d[1]-d[0],angle_after_shape_gain=d[2]-d[1],cycle_gains=cy[1]-cy[0],geometry=measure(old,a))
    put(OUT/'reference_017B.json',obj)
    print('reference',obj['geometry']['rms_um'],obj['geometry']['peak_um'],obj['shape_gain'],flush=True)
def chart_sweep():
    rows0=[]
    for j in range(5):
        for s in [-1,1]:
            for r in [6.,12.,24.]:
                v=propose('A',np.zeros(5),np.eye(5)[j]*(s*r))
                z=dict(mode=j+1,sign=s,radius_um=r,feasible=v is not None,rms_um='',peak_um='',vol_mm3='',fraction='',reasons='')
                if v:
                    t=v['total']
                    z.update(rms_um=t['rms_um'],peak_um=t['peak_um'],vol_mm3=t['moved_mm3'],fraction=v['step_fraction'],
                        reasons=','.join(map(str,v['rejected_geometry'])))
                print('geometry',j,s,r,z['rms_um'],z['fraction'],flush=True)
                rows0.append(z)
    savecsv(OUT/'geometry_calibration.csv',rows0)
if __name__=='__main__':
    if 'chart' in sys.argv:chart_sweep()
    else:historical()
