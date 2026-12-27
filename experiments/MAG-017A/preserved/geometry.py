"""MAG-015. Independent level sets, 0.5 mm lattice, one Z pull interval. mm, mg, ms."""
from solid import *
from scipy.spatial.transform import Rotation
VQ=np.array([np.pi*25*2.5,DIM.prod()])
TARGETS=np.array([13200+VQ.sum(),2800.])
BASE=S['datum_mm']; PCB_Y=BASE+S['cover_mm']+DIM[1]/2
def rotation(d):
    a,b=d['tilt_deg']
    return Rotation.from_rotvec(np.deg2rad([a,0,b])).as_matrix()
def box_sdf(p,b):
    h=abs(p)-b
    return np.linalg.norm(h.clip(0),axis=-1)+np.minimum(h.max(-1),0)
def rigid(p,d):
    a=(p-d['Q'][0])@rotation(d)
    r=np.hypot(a[...,0],a[...,2])-5
    h=abs(a[...,1])-1.25
    return np.hypot(r.clip(0),h.clip(0))+np.minimum(np.maximum(r,h),0),box_sdf(p-d['Q'][1],DIM/2)
def surfaces(d):
    # Material-point correspondence, including the rotation of each battery point.
    t=np.arange(108)*np.pi/54
    def disk(x,y):
        return np.c_[np.cos(t)*x,np.full_like(t,y),np.sin(t)*x]
    a=[disk(5,h) for h in np.linspace(-1.25,1.25,11)]
    a+= [disk(r,h) for h in (-1.25,1.25) for r in np.arange(.125,5,.25)]
    p=grid([np.linspace(-r/2,r/2,int(4*r+1)) for r in DIM])
    return np.vstack(a)@rotation(d).T+d['Q'][0],p[(abs(p)==DIM/2).any(1)]+d['Q'][1]
def demould(a):
    return np.minimum(np.maximum.accumulate(a,axis=2),np.maximum.accumulate(a[:,:,::-1],axis=2)[:,:,::-1])
def save(name,d,a,geo,**kw):
    assert geo['ok'] and abs(d['Q'][1][1]-PCB_Y)<1.e-9
    z=dict(id=name,model=S['model'],pose=d,geometry=geo,hashes=[sha(u) for u in a],**kw)
    z['key']=digest([S,z['hashes'],d])
    pack(OUT/'design'/(name+'.npz'),a=np.stack(a))
    put(OUT/'design'/(name+'.json'),z)
    return z
def restore(name):
    r=read(OUT/'design'/(name+'.json'))
    a=load(OUT/'design'/(name+'.npz'))['a']
    assert [sha(u) for u in a]==r['hashes'] and digest([S,r['hashes'],r['pose']])==r['key']
    return r['pose'],a,r
def level(a,t):
    q=brentq(lambda b:sum(volume(x,b) for x in a)-t,-1.,1.,xtol=1e-9)
    return [x+q for x in a],q
def inspect(d,a):
    r=dict(ok=False)
    def fail(k):return dict(r,reason=k)
    f,u,v=a
    vols=np.array([volume(x) for x in a])
    gel=vols[0]-VQ.sum()-vols[1:].sum()
    r.update(gel=gel,cores=vols[1:],mg=gel*1.07+vols[1:].sum()*1.876+1302)
    if abs(gel-10400)>52 or abs(vols[1:].sum()-2800)>14 or min(vols[1:])<350:return fail('volume')
    m=[x>0 for x in a]
    if any(nd.label(x)[1]!=1 for x in m):return fail('island')
    if any(np.any(np.sum(np.diff(x.astype('i1'),axis=2)>0,axis=2)>1) for x in m):return fail('undercut')
    bat,pcb=[x.reshape(SH) for x in rigid(XYZ,d)]
    inside=(bat<=0).astype(int)+(pcb<=0)+m[1]+m[2]
    if np.any((inside>1)|((inside>0)&~m[0])):return fail('collision')
    glue=m[0]&(inside==0)
    if nd.label(glue)[1]!=1 or nd.label(~m[0])[1]!=1:return fail('cavity_or_split')
    # Existence of a connected clearance path in rubber between the two inserts.
    reach=glue&(np.minimum(bat,pcb)>=.25)&(f>=.35)&(u<=-.35)&(v<=-.35)
    labels,n=nd.label(reach)
    path=np.intersect1d(labels[reach&(bat<1)],labels[reach&(pcb<1)])
    if not len(path):return fail('lead')
    thick=[]
    for x in m:
        sl=nd.find_objects(x.astype('i1'))[0]
        w=nd.distance_transform_edt(np.pad(x[sl],1))*H
        labels,n=nd.label(w>=1.5);s=np.sort(np.bincount(labels.ravel())[1:])
        thick.append([w.max(),n,int(s[:-1].sum())])
        if not n or (n>1 and s[-2]>6):return fail('neck')
    p,b,c=[edge(x,True) for x in a]
    r.update(spans=np.ptp(p,axis=0),lower=p.min(0),upper=p.max(0),thickness=thick,lead=True)
    if np.any(p.min(0)<[-1e-5,-1e-5,-12.00001]) or np.any(p.max(0)>[100.00001,18.00001,12.00001]):return fail('domain')
    tree=cKDTree(p)
    gaps=[rigid(surfaces(d)[0],d)[1].min(),*(x.min() for x in rigid(p,d)),cKDTree(b).query(c)[0].min()]
    for x in [b,c]:gaps.extend([tree.query(x)[0].min(),*(j.min() for j in rigid(x,d))])
    r.update(clearances_mm=gaps,min_gap=min(gaps),trial_margin_mm=min(gaps)-1,
             mean_z=[XYZ[x.ravel(),2].mean() for x in m],asymmetry=[np.mean(x!=x[:,:,::-1]) for x in m])
    if min(gaps)<1.045:return fail('bridge')
    # Whole PCB footprint over the fixed manufacturing datum.
    q=d['Q'][1]
    x=grid([q[0]+np.linspace(-9,9,73),BASE+np.linspace(0,1.5,7),q[2]+np.linspace(-6.5,6.5,53)])
    r['cover_min_field']=interp(f,x).min()
    if r['cover_min_field']< -1e-6 or q[1]!=PCB_Y:return fail('cover')
    return dict(r,ok=True,reason='ok')
# Explicit seed schedule. Battery xyz, PCB xz, battery tilt about X and Z, three independent lateral amplitudes.
SEEDS=[
 ('019',[29.35,5.9,.24],[44.95,-.12],[3,5],[.13,-.09,.08]),
 ('037',[46.0,9.7,-.45],[30.9,.42],[-6,-8],[-.29,.35,-.28]),
 ('019',[28.7,7.4,-.73],[44.7,.33],[9,-7],[.41,.31,-.32]),
 ('037',[45.2,8.9,.25],[29.95,-.29],[4,11],[.14,-.17,.15]),
 ('019',[29.4,6.6,.4],[44.5,-.35],[-7,9],[-.27,-.21,.3]),
 ('037',[45.65,9.6,.1],[30.2,-.04],[2,-3],[-.06,.05,-.09])]
def generate(seed,sym=False):
    base,bat,pcb,tilts,z=SEEDS[seed]
    src=ROOT.parent/'MAG-013'/'next_start'/('3163_'+base)
    a=load(src/'material.npz')['a']
    rec=read(src/'manifest.json')
    assert [sha(x) for x in a]==rec['hashes']
    d=dict(Q=[bat,[pcb[0],PCB_Y,pcb[1]]],tilt_deg=tilts,angles=rec['rigid']['angles'][:2],
           parent='3163_'+base,seed=seed,symmetric=sym)
    raw=[]
    for k,(f,g) in enumerate(zip(a,z)):
        x=XYZ.copy()
        x[:,2]-=g*(.68+.45*np.sin(.093*x[:,0]+k)+.11*np.cos(.3*x[:,1]))
        raw.append(interp(f,x).reshape(SH))
    cell,box=[x.reshape(SH) for x in rigid(XYZ,d)]
    # Flat supported pad with clearance for the PCB probe. No void beneath the plate.
    need=np.maximum(1.55-cell,1.55-box)
    q=np.array(d['Q'][1])
    pad=box_sdf(XYZ-q,[9.8,2,7.1]).reshape(SH)
    need=np.maximum(need,1.5-pad)
    y=Y[None,:,None]
    cap=np.minimum.reduce([XYZ[:,0],100-XYZ[:,0],XYZ[:,1]-BASE,18-XYZ[:,1],12-abs(XYZ[:,2])]).reshape(SH)
    if sym:need=np.maximum(need,need[:,:,::-1])
    def outer(t):
        g=np.minimum(np.maximum(raw[0]+t,need),cap)
        if sym:g=(g+g[:,:,::-1])/2
        return demould(g)
    h=brentq(lambda x:volume(outer(x))-TARGETS[0],-2.,1.,xtol=1e-9)
    f=outer(h)
    exc=np.minimum(cell,box)-1.46
    near=((raw[1]>-1.4)|(raw[2]>-1.4))
    clearance=cKDTree(edge(f,True)).query(XYZ[near.ravel()])[0]
    exc[near]=np.minimum(exc[near],np.sign(f[near])*clearance-1.38)
    if sym:exc=np.minimum(exc,exc[:,:,::-1])
    core=[np.minimum(np.minimum(v,exc),1.22-nd.distance_transform_edt(v<=0)*H) for v in raw[1:]]
    if sym:core=[(v+v[:,:,::-1])/2 for v in core]
    cores,k=level([demould(v) for v in core],2800)
    return d,raw,[f,*cores],dict(shell_level=h,core_level=k)
def birth(seed,sym=False):
    name=f'S{seed:02d}'+('s' if sym else '')
    d,raw,a,repair=generate(seed,sym)
    g=inspect(d,a)
    r=dict(id=name,seed=seed,pose=d,ok=g['ok'],reason=g['reason'],gap=g.get('min_gap'),repair=repair,
           raw_mm3=[volume(x) for x in raw],raw_hash=[sha(x) for x in raw],repaired=[sha(x) for x in a])
    if g['ok']:save(name,d,a,g,source='starter',repair=repair)
    put(OUT/'generation'/(name+'.json'),r)
    log(name,r['reason'],r['gap'],g.get('mean_z'),repair)
    return r
if __name__=='__main__':table('generation',[birth(i) for i in range(len(SEEDS))])
