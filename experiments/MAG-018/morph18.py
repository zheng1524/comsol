"""Five smooth joint shape directions with independent hard-volume restoration. No dynamics."""
from base18 import *
from scipy.optimize import brentq
from functools import lru_cache
DES=OUT/'designs'
DES.mkdir(exist_ok=True)
def unit(v):
    r=np.linalg.norm(v)
    if r<1.e-12:raise ValueError('degenerate')
    return v/r
def measure(x,y):
    result=[]
    for f,g in zip(x,y):
        u=sh.edge(f);v=sh.edge(g)
        q=sh.surface_displacement(f,g,u);w=-sh.surface_displacement(g,f,v)
        both=np.r_[q,w]
        removed=sh.volume(f)-sh.volume(np.minimum(f,g))
        added=sh.volume(g)-sh.volume(np.minimum(f,g))
        result.append(dict(rms_um=1e3*np.mean(both**2)**.5,peak_um=1e3*np.max(abs(both)),p95_um=1e3*np.percentile(abs(both),95),
                           moved_mm3=.5*(added+removed),added_mm3=added,removed_mm3=removed))
    return dict(parts=result,rms_um=np.mean([t['rms_um']**2 for t in result])**.5,
         peak_um=max(t['peak_um'] for t in result),moved_mm3=sum(t['moved_mm3'] for t in result))
def interval(t):
    d=sh.demould(t)
    return np.where((t<=0)&(d>0),d,t)
@lru_cache(1)
def chart(root):
    p,base=historic(root)
    x,y,z=np.meshgrid(sh.X,sh.Y,sh.Z,indexing='ij',sparse=True)
    guard=np.clip(np.minimum(np.minimum((100-x)/2,x/2),np.minimum(np.minimum(y,18-y)/1.5,(12-abs(z))/1.25)),0,1)
    clear=np.clip((np.hypot((abs(x-p['Q'][1][0])-3).clip(0),(abs(z-p['Q'][1][2])-4).clip(0))-.5)/2.5,0,1)
    # Smooth taper confines perturbations to real interfaces and respects the optical channel.
    guards=np.array([guard*clear*np.clip((3-abs(g))/1.5,0,1) if i==0 else guard*np.clip((3-abs(g))/1.5,0,1) for i,g in enumerate(base)])
    # A low negative latent value can occur near the OTHER core. Keep each
    # control in its own surface neighbourhood, preventing detached islands.
    for i in (1,2):
        dst=sh.nd.distance_transform_edt(base[i]<=0)*sh.H
        guards[i]*=np.clip((1.6-dst)/.8,0.,1.)
    nx,ny,nz=sh.deriv(base[0]);nm=sh.norm(base[0])
    foot=np.clip((ny/nm-.1)/.65,0,1)*np.clip((9-y)/4,0,1)
    fore=np.tanh((x-66)/12.);side=np.tanh(z/4.)
    s=sh.norm(base[0])*guards[0]
    # Modes 0..2 redistribute the exterior, modes 3..4 redistribute both magnetic cores.
    out=np.zeros((5,*base.shape))
    for i,field in enumerate([foot*fore,foot*side,foot*fore*side]):
        out[i,0]=field*s
    for i in (1,2):
        gx,gy,gz=sh.deriv(base[i])
        out[3,i]=guards[i]*gx*(1 if i==1 else -1)
        out[4,i]=guards[i]*gz*(1 if i==1 else -1)
    # First-order volume tangents. Use surface intersections for the physical RMS metric.
    for k,f in enumerate(base):
        h=np.clip(f/.65,-1,1);r=(1+np.cos(np.pi*h))
        for i in range(len(out)):
            out[i,k]-=guards[k]*np.sum(r*out[i,k])/np.sum(r*guards[k])
    M=np.zeros((5,5))
    for k,f in enumerate(base):
        pts=sh.edge(f);iw=sh.simplex(np.ascontiguousarray(pts))
        norm=sh.interp(sh.norm(f),iw=iw)
        q=np.array([sh.interp(row[k],iw=iw)/norm for row in out])
        M+=q@q.T/(3*len(pts))
    val,vec=np.linalg.eigh(M);assert val.min()>1.e-6
    T=(vec*(val**-.5))@vec.T
    return p,base,guards,out,T
def reconstruct(root,q):
    p,a,guards,bank,T=chart(root)
    q=np.array(q,float)
    if not np.any(q):return p,a.copy()
    raw=a+np.einsum('i,ijklm->jklm',T@q*.001,bank,optimize=True)
    trial=[]
    for i,(f,b,g) in enumerate(zip(a,raw,guards)):
        def vol(t):return sh.volume(t)-(sh.window(t,np.array(p['Q'][1]),n=36)[0] if i==0 else 0.)
        target=vol(f)
        def fld(t):return interval(b+t*g)
        step=brentq(lambda t:vol(fld(t))-target,-.4,.4,xtol=1e-10)
        t=fld(step)
        assert abs(vol(t)-target)<1.e-5
        trial.append(t)
    return p,np.array(trial)
def propose(root,q,step,limit=55.,peak=360.):
    q=np.array(q,float);step=np.array(step,float)
    p,base,_,_,_=chart(root)
    _,parent=reconstruct(root,q)
    tr=[]
    for k in range(9):
        dx=step*(.72**k);w=q+dx
        try:
            _,a=reconstruct(root,w);rec=sh.inspect(a,p['Q'])
            if not rec['ok']:
                tr.append(rec['reason']);continue
            total=measure(base,a)
            if total['rms_um']>limit or total['peak_um']>peak:
                tr.append('geometry_budget');continue
            local=total if not np.any(q) else measure(parent,a)
            if local['rms_um']<.35:return None
            return dict(root=root,q=w,step=dx,step_fraction=.72**k,delta=local,total=total,
                 rejected_geometry=tr,geometry=rec,hashes=[hasharray(f) for f in a],pose=p)
        except (ValueError,AssertionError) as err:tr.append(str(err)[:100])
    return None
def keep(name,rec):
    p=DES/(name+'.json')
    if p.exists():
        saved=read(p)
        assert saved['hashes']==rec['hashes']
        return saved
    put(p,rec)
    return rec
def design(n):
    rec=read(DES/(n+'.json'))
    f=DES/(n+'.npz')
    if f.is_file():
        p,a=historic(rec['root']);patch=load(f)
        a.ravel()[patch['idx']]=patch['values']
    else:p,a=reconstruct(rec['root'],rec['q'])
    assert p==rec['pose'] and [hasharray(f) for f in a]==rec['hashes']
    return p,a
def freeze_patch(n):
    rec=read(DES/(n+'.json'));_,a=design(n)
    if (DES/(n+'.npz')).exists():return
    _,a0=historic(rec['root'])
    i=np.flatnonzero(a.ravel()!=a0.ravel()).astype('i4')
    f=DES/(n+'.npz')
    pack(f,idx=i,values=a.ravel()[i])
    z=load(f);a0.ravel()[z['idx']]=z['values']
    assert [hasharray(f) for f in a0]==rec['hashes']
if __name__=='__main__':
    from mesh18 import meshdata
    root='A'
    for i in (range(3,5) if "core" in sys.argv else range(5)):
        for s in [1,-1]:
            r=propose(root,np.zeros(5),np.eye(5)[i]*s*12)
            if r:
                p,a=reconstruct(root,r['q']);g,m=meshdata(root,'L',p,a)
                print(i,s,'rms peak gap',*[round(z,4) for z in (r['delta']['rms_um'],r['delta']['peak_um'],r['geometry']['min_gap'])],r['rejected_geometry'],flush=True)
            else:print('unusable',i,s,flush=True)
