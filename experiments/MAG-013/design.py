from archive import OLD,NAMES
from geometry import decode,inspect
from common import *
from material import Grid
BASE=['3163_019','3163_037']
def sha(a):return hashlib.sha256(np.ascontiguousarray(a,dtype='<f8').tobytes()).hexdigest()
def hashes(a):return [sha(x) for x in a]
def path(tag):return OUT/'design'/(tag+'.json')
def frozen():
    a=dict(origin=S['origin'],configuration=digest(S),archive=digest(read(OUT/'archive.json')),units=NAMES,
      baseline=BASE,guard=[None,float(np.deg2rad(1.)**2),.055,.00010],guard_policy='if baseline or A prediction reaches guard, project verified risks to guard or nonincrease if already above; monitoring only if unverified',
      hard=dict(det_min=.5,det_max=1.6,penetration_mm=.25,bond_mm=1.,mean_support=[.8,1.2],inverted_Qyy=0,
        flight_ms=2.5,peak_roll_deg=12.,max_abs_side_mm=2.,persistent='at least two adjacent T with |dZ|>0.35 mm each, same direction AND load-weighted integral of |vz|>0.50 mm each',
        deceleration='hold if mean last two < 0.75 * mean first two, decline >0.08 mm; or two successive drops and last < 0.70 * maximum, decline >0.08 mm',
        side_guard='scored window',full_mean_and_last_two_mean_positive=True,nonpositive_port_fail=True,geometry='MAG-012 inspect',self='MAG-012 sampled',orth_error=1e-8),
      noise_D=.003,FD_h=.001,FD_delta_floor=[1.e-8,1.e-12,1.e-10,1.e-11],FD_rel_error=.05,
      target_surface_RMS_mm=.022,peak_mm=.20,at_most_parallel=2,charged_caps=[14,12],
      protocol='only unambiguously improved admissible steps may parent a child; 1T,2T,transient and isolated backsteps diagnostic only; guard values are intervention triggers, hard tests independent')
    p=OUT/'frozen.json'
    if not p.exists():
        assert not (OUT/'budget.json').exists()
        put(p,dict(a,registered=now()))
    else:
        saved=read(p);saved.pop('registered');assert saved==a
    return a
def save(tag,z,f,parent=None,**kw):
    g=inspect(f,z['Q']);assert g['ok'],g
    rec=dict(id=tag,parent=parent,z=z,hashes=hashes(f),geometry=g,**kw)
    if path(tag).exists():
        assert read(path(tag))['hashes']==rec['hashes'];return
    if parent and "towards" not in kw:
        _,old=fields(parent)
        data={}
        for i,(a,b) in enumerate(zip(f,old)):
            idx=np.flatnonzero(a!=b).astype('i4')
            data['i%d'%i]=idx;data['a%d'%i]=a.ravel()[idx]
        pack(path(tag).with_suffix('.npz'),**data)
    put(path(tag),dict(rec,saved=now()))
def fields(tag):
    p=path(tag)
    if not p.exists():
        assert tag in BASE
        z=read(OLD/'proposals'/(tag+'.json'))['z']
        f,g=decode(z);assert g['ok']
        save(tag,z,f,source='MAG-012')
        return z,f
    rec=read(p);z=rec['z']
    if (ROOT/'next_start'/tag/'manifest.json').exists():
        from restart import restored
        fixed,f=restored(tag)
        assert fixed=={k:z[k] for k in ('Q','angles')}
    elif rec['parent'] is None:f=decode(z)[0]
    elif 'towards' in rec:
        parent,f=fields(rec['parent']);_,target=fields(rec['towards'])
        f=[a+rec['scale']*(b-a) for a,b in zip(f,target)]
    else:
        parent,f=fields(rec['parent']);assert z==parent
        d=load(p.with_suffix('.npz'))
        for i,a in enumerate(f):a.flat[d['i%d'%i]]=d['a%d'%i]
    assert hashes(f)==rec['hashes']
    return z,f
def model(tag):
    z,f=fields(tag)
    return Grid(z,S['mu']['ABS'],f)
def result(tag):return read(OUT/'runs'/(tag+'.json'))
