"""Independent static candidate designs, no solver. Input path: experiments/MAG-016.
Use exactly the 97ebd08 MAG-016 geometry module. No writes to the repository.
"""
import os,sys,tempfile,shutil,argparse,json
from pathlib import Path
from functools import partial
for var in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):os.environ[var]='1'
import numpy as np
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq
from scipy import ndimage as nd

def attach(folder):
    global g,x,y,z,cap,reference
    reference=Path(folder).resolve()
    tmp=tempfile.TemporaryDirectory()
    for filename in ('common.py','geometry.py','solid.py','config.json'):
        shutil.copy2(reference/filename,tmp.name)
    sys.path.insert(0,tmp.name)
    import geometry
    g=geometry
    assert g.SH==(205,41,53) and g.BASE==1.5 and g.PCB_Y==5
    x,y,z=g.X[:,None,None],g.Y[None,:,None],g.Z[None,None,:]
    cap=np.minimum(np.minimum(np.minimum(x-.75,99.25-x),np.minimum(y-1.5,17.68-y)),11.76-abs(z))
    return tmp

class Reject(ValueError):pass

def fuse(a,b,w):
    return np.maximum(a,b)+np.maximum(w-np.abs(a-b),0)**2/(4*w)

def place(rng,L,seed):
    # The plate is horizontal, with continuous encapsulation under its complete footprint.
    un=rng.uniform
    pcb=[50+un(-1,1)*(L/2-11),5.,un(-2.5,2.5)]
    for _ in range(150):
        q=[50+un(-1,1)*(L/2-6),un(4.5,14.8),un(-4.9,4.9)]
        tilt=un(-36,36,2)
        d=dict(parent='new_%06d'%seed,seed=seed,Q=[q,pcb],angles=un(-180,180,2).tolist(),tilt_deg=tilt.tolist(),symmetric=False)
        bat=g.surfaces(d)[0]
        if np.min(g.box_sdf(bat-pcb,g.DIM/2))<1.64:continue
        if bat[:,1].min()<3.14 or bat[:,1].max()>16.04 or abs(bat[:,2]).max()>10.1:continue
        return d
    raise Reject('rigids')

def level(fun,target,lo,hi):
    def f(t):return g.volume(fun(t))-target
    if f(lo)>0 or f(hi)<0:raise Reject('room')
    shift=brentq(f,lo,hi,xtol=2e-9)
    return fun(shift)

def core(rng,L,V,room):
    # Choose an unoccupied point. No prescribed order, polarity or side relative to the PCB.
    un=rng.uniform
    domain=np.minimum(room, L/2-abs(x-50))
    free=np.argwhere(domain[::4,::3,::3]>2.0)
    if not len(free):raise Reject('empty')
    X,Y,Z=g.LO+free[rng.integers(len(free))]*[2,1.5,1.5]
    p=un(1.65,3.55)
    ang=un(-.53,.53)
    t=np.cos(ang)*(x-X)+np.sin(ang)*(y-Y)
    u=np.cos(ang)*(y-Y)-np.sin(ang)*(x-X)
    ar=un(1.03,2.8);br=un(.62,1.4)
    s=np.tanh(t/9)
    u=u-un(-2.,2.)*s*s
    v=z-Z-un(-2.8,2.8)*s
    w=(abs(t/ar)**p+abs(u/(br*(1+un(-.23,.23)*s)))**p+abs(v)**p)**(1/p)
    # Limit the gradient magnitude of the distance-like field around the interface.
    fn=lambda a:g.demould(-fuse(w-a,-domain,1.65))
    q=level(fn,V,1.,16.)
    if nd.label(q>0)[1]!=1:raise Reject('island')
    return q

def shell(rng,L,need):
    # Independently drawn smooth spatial field. Component cover is a lower bound only.
    un=rng.uniform
    def randomline(v):
        t=np.linspace(-1,1,5)
        return CubicSpline(t,un(-v,v,5),bc_type='natural')(np.clip((x-50)/(L/2),-1,1))
    c=8.55+randomline(2.45)
    zc=randomline(2.3)
    h=np.clip(6.55+randomline(2.55),3.3,8.7)
    w=np.clip(8.7+randomline(3.2),5.,11.3)
    p=un(1.85,3.7)
    a0=abs((x-50)/(L/2))**un(3.,8.)
    phi=7*(1-(a0+abs((y-c)/h)**p+abs((z-zc)/w)**p)**(1/p))
    def outline(t):return g.demould(np.minimum(cap,fuse(phi+t,need,2.6)))
    return level(outline,g.TARGETS[0],-5.8,5.8)

def draw(seed):
    rng=np.random.default_rng(seed)
    L=rng.uniform(53.,94.)
    d=place(rng,L,seed)
    bat,pcb=[a.reshape(g.SH) for a in g.rigid(g.XYZ,d)]
    room=np.minimum(np.minimum(bat,pcb)-1.68,cap-1.76)
    v=rng.uniform(390,2410)
    f1=core(rng,L,v,room)
    dist=nd.distance_transform_edt(f1<=0)*g.H
    f2=core(rng,L,2800-v,np.minimum(room,dist-1.98))
    pad=g.box_sdf(g.XYZ-d['Q'][1],[9.75,2,7.25]).reshape(g.SH)
    need=np.maximum(1.68-np.minimum(bat,pcb),1.50-pad)
    # Approximate a distance band using distance to the nearest inside sample.
    inner=nd.distance_transform_edt((f1<=0)&(f2<=0))*g.H
    need=fuse(need,2.04-nd.gaussian_filter(inner,1.45),1.6)
    a=shell(rng,L,need)
    fields=np.asarray([a,f1,f2]).clip(-8,8)
    # Inside the cores the outer field must stay positive, even far from its free boundary.
    fields=np.round(fields,5)
    geom=g.inspect(d,fields)
    if not geom['ok']:raise Reject(geom['reason'])
    return d,fields,geom

def store(name,d,a,geo,out):
    folder=Path(out)
    if (folder/(name+'.json')).exists() or (folder/(name+'.npz')).exists():raise FileExistsError(name)
    z=dict(id=name,model=g.S['model'],pose=d,geometry=geo,hashes=[g.sha(u) for u in a],
           source='MAG017_initial_geometry_only',dynamics='not_evaluated')
    z['key']=g.digest([g.S,z['hashes'],d])
    g.pack(folder/(name+'.npz'),a=a)
    g.put(folder/(name+'.json'),z)
    return z

def readseed(folder,name):
    path=Path(folder)/name
    meta=g.read(path.with_suffix('.json'))
    array=g.load(path.with_suffix('.npz'))['a']
    assert meta['hashes']==[g.sha(u) for u in array]
    assert g.digest([g.S,meta['hashes'],meta['pose']])==meta['key']
    geo=g.inspect(meta['pose'],array)
    assert geo['ok'],geo
    np.testing.assert_allclose(geo['cores'],meta['geometry']['cores'],atol=1.e-5)
    return meta['pose'],array,geo

if __name__=='__main__':
    arg=argparse.ArgumentParser()
    arg.add_argument('mag016')
    arg.add_argument('--out',default='pool')
    arg.add_argument('--start',type=int,default=18000)
    arg.add_argument('--count',type=int,default=8)
    arg.add_argument('--check',action='store_true')
    opt=arg.parse_args()
    tmp=attach(opt.mag016)
    out=Path(opt.out)
    if opt.check:
        names=sorted(out.glob('*.npz'))
        if not names:raise ValueError('empty seed directory')
        for npz in names:
            pose,a,c=readseed(out,npz.stem)
            print(npz.stem,c['cores'],c['gel'],c['min_gap'])
    else:
        out.mkdir(exist_ok=True,parents=True)
        for sid in range(opt.start,opt.start+opt.count):
            try:
                d,a,geo=draw(sid)
                name='N%d'%sid
                store(name,d,a,geo,out)
                print(name,np.round(geo['spans'],1),np.round(geo['cores']),round(geo['min_gap'],2),flush=True)
            except Reject as e:print('skip',sid,str(e),flush=True)
