"""MAG-005 signed rotating Gaussian fields, separate width functions and rigid inserts.
Q has order battery, PCB. Lengths in mm, basis rotations in radians, magnet angles in degrees.
"""
from solid import *
from copy import deepcopy

VB=np.pi*25*2.5
VQ=np.array([VB,DIM.prod()])
def unit(r,body=False,small=False):
    u=r.uniform
    if body and not small:
        return [u(5,95),u(5.2,12.8),u(15,40),u(3.3,7.2),u(-.18,.18),u(.45,1.35)]
    return [u(2,98),u(1.,17.),u(2,10) if small else u(5,23),u(1.2,4.8),u(-.65,.65),r.choice([-1,1])*u(.3,1.4)]

def randomq(r):
    return [[r.uniform(8,92),r.uniform(4,14),r.uniform(-1.8,1.8)],
            [r.uniform(12,88),r.uniform(4.5,13.5),r.uniform(-1.7,1.7)]]

def birth(r):
    A=[unit(r,True) for _ in range(r.integers(3,8))]
    A.append(unit(r,True,True)); A[-1][-1]=-abs(A[-1][-1])
    M=[unit(r) for _ in range(r.integers(4,9))]
    M[0][-1]=abs(M[0][-1]);M[-1][-1]=-abs(M[-1][-1])
    return dict(A=A,M=M,W=[unit(r) for _ in range(5)],V=[unit(r) for _ in range(5)],
                Q=randomq(r),angles=r.uniform(-180,180,3).tolist())

def field(lumps):
    a=np.zeros(SH[:2])
    for x,y,h,k,o,w in lumps:
        c,s=np.cos(o),np.sin(o)
        u=X[:,None]-x;v=Y[None,:]-y
        a+=w*np.exp(-.5*(((c*u+s*v)/h)**2+((c*v-s*u)/k)**2))
    return a

def sdf_box(d,b):
    h=abs(d)-b
    return np.linalg.norm(h.clip(0),axis=-1)+np.minimum(h.max(-1),0)

def rigid(p,Q):
    a=p-Q[0];b=p-Q[1]
    h=np.stack([np.hypot(a[...,0],a[...,2])-5,abs(a[...,1])-1.25],-1)
    cell=np.hypot(*np.moveaxis(h.clip(0),-1,0))+np.minimum(h.max(-1),0)
    box=sdf_box(b,DIM/2)
    u=np.stack([abs(b[...,0])-3,b[...,1]+2,abs(b[...,2])-4],-1)
    win=np.linalg.norm(u.clip(0),axis=-1)+np.minimum(u.max(-1),0)
    return cell,box,win

def gaps(Q):
    d=abs(Q[0]-Q[1])
    horiz=np.hypot(max(0,d[0]-9),max(0,d[2]-6.5))-5
    g=np.hypot(max(0,horiz),max(0,d[1]-3.25))
    port=np.hypot(max(0,d[0]-3),max(0,d[2]-4))-5
    w=np.hypot(max(0,port),max(0,Q[0,1]-Q[1,1]+.75))
    return g,w

def admissible(Q):
    marg=np.array([[5,1.25,5],DIM/2])+1.48
    return (np.all(Q>=[0,0,-12]+marg) and np.all(Q<=[100,18,12]-marg)
            and min(gaps(Q))>=1.1)

def level(raw,cap,need,target,Q):
    # Jointly threshold the full solid, correcting only the mandatory insert envelope.
    scale=np.maximum(.03,np.hypot(*np.gradient(raw,H)))
    def make(h):
        a=np.minimum(((raw-h)/scale)[:,:,None],cap)
        return np.maximum(a,need) if need is not None else a
    def mismatch(h):
        a=make(h)
        return volume(a)-target-(window(a,Q[1],n=16)[0] if need is not None else 0.)
    lo,hi=raw.min()-1e-3,raw.max()+1e-3
    if mismatch(lo)<0 or mismatch(hi)>0:return None,None
    shift=brentq(mismatch,lo,hi,xtol=1.e-8)
    return make(shift),shift

def inspect(fields,Q,strict=True):
    Q=np.asarray(Q)
    f=fields[0];cores=fields[1:]
    rec=dict(ok=False)
    def fail(why):
        rec['reason']=why
        return rec
    if not admissible(Q):return fail('devices_or_window')
    if not 1<=len(cores)<=3:return fail('core_count')
    vol=np.array([volume(a) for a in cores])
    rec.update(cores=vol)
    if vol.min()<350:return fail('small_core')
    port,depth=window(f,Q[1],n=36)
    gel=volume(f)-port-vol.sum()-VQ.sum()
    rec.update(gel=gel,window=port,min_depth=depth,mg=gel*1.07+vol.sum()*1.876+1302)
    if abs(gel-10400)>52 or abs(vol.sum()-2800)>14:return fail('volume')
    masks=[a>0 for a in fields]
    if any(nd.label(a)[1]!=1 for a in masks):return fail('island')
    if any(np.any((np.diff(a.astype('i1'),axis=2)>0).sum(2)>1) for a in masks):return fail('undercut')
    b,c,t=[a.reshape(SH)<=0 for a in rigid(XYZ,Q)]
    q=Q[1]
    on=(abs(X-q[0])<=3)[:,None]&(abs(Z-q[2])<=4)[None,:]
    if depth<1 or np.any(((np.diff(masks[0].astype('i1'),axis=1)>0).sum(1)>1)&on):return fail('window')
    ins=sum([b.astype('i1'),c,*masks[1:]])
    if np.any((ins>1)|((ins>0)&~masks[0])|(t&~c&(ins>0))):return fail('collision')
    if nd.label(masks[0]&(ins==0)&~t)[1]!=1:return fail('gel_split')
    if nd.label(~masks[0]|t)[1]!=1:return fail('cavity')
    thick=[]
    for a in masks:
        sl=nd.find_objects(a.astype('i1'))[0]
        d=nd.distance_transform_edt(np.pad(a[sl],1))*H
        ids,n=nd.label(d>=1.5)
        sizes=np.sort(np.bincount(ids.ravel())[1:])
        thick.append([d.max(),n,int(sizes[:-1].sum())])
        if not n or (n>1 and sizes[-2]>6):return fail('thin_neck')
    p=edge(f,strict)
    if np.any(p.min(0)<[-.00001,-.00001,-12.00001]) or np.any(p.max(0)>[100.00001,18.00001,12.00001]):return fail('domain')
    rec.update(spans=np.ptp(p,axis=0),lower=p.min(0),upper=p.max(0),thickness=thick)
    checks=[*gaps(Q),*(h.min() for h in rigid(p,Q)[:2])]
    tree=cKDTree(p);prev=[];pieces=[]
    for a in cores:
        u=edge(a,strict)
        checks+= [tree.query(u)[0].min(),*(h.min() for h in rigid(u,Q))]
        checks+= [s.query(u)[0].min() for s in prev]
        prev.append(cKDTree(u))
        pieces.append(dict(center=XYZ[(a>0).ravel()].mean(0),lo=u.min(0),hi=u.max(0),size=np.ptp(u,axis=0)))
    rec.update(clearances=checks,min_gap=min(checks),pieces=pieces)
    if min(checks)<1.045:return fail('bridge')
    return dict(rec,ok=True,reason='ok')

def decode(z):
    Q=np.array(z['Q'])
    def fail(why,**kw):return None,dict(ok=False,reason=why,**kw)
    if not admissible(Q):return fail('devices_or_window')
    cell,box,port=[a.reshape(SH) for a in rigid(XYZ,Q)]
    need=1.48-np.minimum(cell,box)
    w=9.+2.45*np.tanh(field(z['W']))
    dom=np.minimum(np.minimum(X,100-X)[:,None],np.minimum(Y,18-Y)[None,:])
    cap=np.minimum(dom[:,:,None],w[:,:,None]-abs(Z))
    f,h=level(field(z['A']),cap,need,13200+VQ.sum(),Q)
    if f is None:return fail('body_capacity')
    if nd.label(f>0)[1]!=1:return fail('island')
    # Euclidean erosion of the actual shell, independent magnetic width and insert exclusions.
    eroded=nd.distance_transform_edt(f>0)*H-1.78
    v=6.65+2.4*np.tanh(field(z['V']))
    permit=np.minimum(np.minimum(eroded,v[:,:,None]-abs(Z)),np.minimum(np.minimum(cell,box),port)-1.38)
    # One pull interval about the magnetic midplane. Suppress isolated satellites
    # before the final solve by restricting to a dilation of substantial excursions.
    mid=len(Z)//2
    permit[:,:,mid:]=np.minimum.accumulate(permit[:,:,mid:],axis=2)
    permit[:,:,mid::-1]=np.minimum.accumulate(permit[:,:,mid::-1],axis=2)
    raw=field(z['M'])
    val=raw[:,:,None]+np.zeros_like(permit)
    val=val[permit>0]
    if len(val)*H**3<2800:return fail('capacity')
    cutoff=np.partition(val,-22400)[-22400]
    ids,n=nd.label((permit>0)&(raw[:,:,None]>=cutoff))
    vols=np.bincount(ids.ravel())*H**3
    seeds=(ids>0)&(vols[ids]>=160.)
    if not seeds.any():return fail('no_bulk')
    reach=2.35-nd.distance_transform_edt(~seeds)*H
    permit=np.minimum(permit,reach)
    mag,m=level(raw,permit,None,2800,Q)
    if mag is None:return fail('capacity')
    label,n=nd.label(mag>0)
    if not 1<=n<=3:return fail('core_count',count=n)
    # Each cut retains its own interpolated zero surface. Outside other components keep negative sign.
    cores=[mag] if n==1 else [np.where((label>0)&(label!=j),-abs(mag)-1.,mag) for j in range(1,n+1)]
    fields=[f,*cores]
    rec=inspect(fields,Q)
    rec.update(levels=[h,m],count=n,excursions=vols[1:])
    return fields if rec['ok'] else None,rec

def correspondence(a,b):
    A=a[1:];B=b[1:]
    overlap=np.array([[np.count_nonzero((x>0)&(y>0))*H**3 for y in B] for x in A])
    valid=overlap>0
    unique=bool(np.all(valid.sum(0)==1) and np.all(valid.sum(1)==1))
    return dict(mm3=overlap,merge=bool(np.any(valid.sum(0)>1)),split=bool(np.any(valid.sum(1)>1)),
                matched=unique,old_for_new=overlap.argmax(0).tolist() if unique else None)
