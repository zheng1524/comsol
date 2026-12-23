"""Reference-space loads with nodal damping, hard boundary and movement checks."""
from material import *
from mechanics import *
from scipy.sparse import csr_matrix
from numba import njit

def transfer(n,ids,p):
    a=(p-LO)*n/(HI-LO)
    base=np.floor(a).astype(int)
    assert base.min()>=0 and np.all(base<n)
    q=grid([[0,1]]*3)
    idx=np.ravel_multi_index((base[:,None]+q).transpose(2,0,1),n+1)
    loc=np.full(np.prod(n+1),-1)
    loc[ids]=np.arange(len(ids))
    index=loc[idx]
    w=np.where(q,a[:,None]-base[:,None],1-a[:,None]+base[:,None]).prod(2)
    if np.min(index)<0:
        if np.max(w[index<0])>1.e-8:raise ValueError('inactive surface')
        index[index<0]=0
    return csr_matrix((w.ravel(),index.ravel(),np.arange(len(p)+1)*8),shape=(len(p),len(ids)))

@njit(cache=True,nogil=True)
def reactions(x,v,r,A,k,px,pz,seg):
    field,gravity=loads(k)
    cells,grad,l,hg,N,w,pr,mass,K,local,mb,I=A
    f=np.zeros_like(x);normal=np.zeros(len(x))
    elastic(x,v,cells,grad,l,hg,N,w,pr,field,f,normal)
    bonds(x,v,r,K,local,I,field,f)
    vel=v[:,1]+DT*(f[:,1]/mass-gravity)
    if not EXPLICIT:
        for i in range(len(x)):vel[i]+=normal_impulse(vel[i],DT*normal[i]/mass[i])
    damp=1-.65*vel/np.sqrt(.03**2+vel**2)
    patches=np.zeros((17,4))
    length=np.zeros(16)
    total=0.;moment=0.;slip=0.
    for i in range(len(x)):
        a=damp[i]*normal[i]
        moment+=a*x[i,0]
        total+=a
        slip+=a*math.sqrt(v[i,0]**2+v[i,2]**2)
    for e in range(len(cells)):
        m=100.
        for j in cells[e]:m=min(m,x[j,1])
        if m>=EPS:continue
        for i in range(len(N)):
            y=0.;b=0.
            for j in range(8):
                y+=N[i,j]*x[cells[e,j],1]
                b+=N[i,j]*damp[cells[e,j]]
            if y<EPS:
                p=KW*w[e,i]*(EPS-y)**2*b
                u=e*len(N)+i
                patches[px[u],pz[u]]+=p
                length[seg[u]]+=p
    return total,moment,slip,patches,length

def curvature(m,z):
    p=XYZ[(m.fields[0]>0).ravel()]
    x=np.linspace(p[:,0].min(),p[:,0].max(),17)
    mid=np.array([p[(p[:,0]>=a)&(p[:,0]<b)].mean(0) for a,b in zip(x,x[1:])])
    mat=transfer(m.n,m.ids,mid)
    xyz=mid+m.offset+np.stack([mat@(a-m.x0) for a in z['x']])
    box,_=case_mask(mid,m.c)
    xyz[:,box]=z['R'][:,None,0]+np.einsum('ni,tji->tnj',mid[box]-m.c,z['R'][:,3:])
    d=np.diff(xyz[:,:,:2],axis=1)
    a=np.unwrap(np.arctan2(d[:,:,1],d[:,:,0]),axis=1)
    k=np.diff(a,axis=1)/np.diff(x).mean()
    return np.pad(k-k[:1],((0,0),(1,1)),mode='edge')

def diagnostics(m,z):
    x,v,r,cm,st=[z[k] for k in ('x','v','R','cm','stats')]
    start=len(x)-1-40 if len(x)==161 else 160
    a=edge(m.fields[0])
    a=a[~case_mask(a,m.c)[1]]
    D=transfer(m.n,m.ids,a)
    floor=np.min(a[:,1,None]+m.offset[1]+D@(x[:,:,1]-m.x0[:,1]).T,axis=0)
    w=grid([[-3,3],[-3.25],[-4,4]])
    port=(r[:,0,1,None]+r[:,4]@w.T).min(1)
    p=m.P
    px=np.clip((p[:,0]*.17).astype(int),0,16)
    pz=np.clip(((p[:,2]+12)/6).astype(int),0,3)
    seg=np.clip((p[:,0]*.16).astype(int),0,15)
    values=[];patch=[];length=[];rms=[]
    # Best fit rigid transform from the soft nodal masses and the rigid-body centroid.
    mass=np.r_[m.mass,m.mb]
    ref=np.vstack([m.x0,m.R0[0]])-cm[0]
    A=arrays(m)
    for i in range(start,len(x)):
        total,moment,slip,pp,ll=reactions(x[i],v[i],r[i],A,i*STRIDE,px,pz,seg)
        assert abs(pp.sum()-total)<1.e-7
        values.append([total,moment/max(total,1.e-12)-cm[i,0],slip/max(total,1.e-12)])
        patch.append(pp);length.append(ll)
        u=np.vstack([x[i],r[i,0]])-cm[i]
        L,_,R=np.linalg.svd((ref.T*mass)@u)
        L[:,-1]*=np.linalg.det(L@R)
        rms.append(np.sqrt((mass@((u-ref@L@R)**2).sum(1))/m.total))
    values=np.array(values)
    actual=values[:-1,0]>.01*m.total*G0
    cov=values[:-1,1][actual]
    # Force counts are sampled at checkpoint instants, not all solver substeps.
    sample=dict(force=values,patch=np.array(patch),length=np.array(length),rms=np.array(rms),
                floor=floor,port=port,kappa=curvature(m,z)[start:],first=start)
    delta=np.diff(cm[start:,0]).reshape(-1,40)
    fwd=delta.clip(0).sum(1);rev=(-delta).clip(0).sum(1)
    score=(cm[-1,0]-cm[start,0])/len(delta)
    assert abs((fwd-rev).mean()-score)<1e-10
    orth=np.max(abs(r[:,3:].transpose(0,2,1)@r[:,3:]-np.eye(3)))
    support=values[:-1,0].mean()/(m.total*G0)
    # All material masses are Lagrangian and immutable. Recompute the full-mass CM at every sample.
    cmerr=np.max(abs((np.einsum('tni,n->ti',x,m.mass)+m.mb*r[:,0])/m.total-cm))
    assert cmerr<1e-10
    checks=dict(det=bool(st[:,0].min()>.5 and st[:,1].max()<1.6),occupied=bool(st[:,2].max()<.25),
                upright=bool(r[:,4,1].min()>0 and orth<1e-8),port=bool(port.min()>0),
                finite=bool(np.isfinite(x).all() and np.isfinite(v).all() and np.isfinite(r).all()),
                bond=bool(st[:,3].max()<1.),support=bool(.8<support<1.2))
    info=dict(J=score if start==160 else None,screen_J=score if start==120 else None,
          cycles=delta.sum(1),forward=fwd,retreat=rev,peak_slip=values[:,2].max(),
          slip_mm_per_cycle=values[:-1,2].sum()*3/len(delta),deform=np.sqrt(np.mean(np.square(rms[:-1]))),
          cop_span=np.ptp(cov) if len(cov) else 0.,weight_ratio=support,flight=1.-actual.mean(),
          det_min=st[:,0].min(),det_max=st[:,1].max(),penetration=st[:,2].max(),
          hard_peak=max(0.,-min(floor[start:])),hard_all=max(0.,-min(floor)),bond=st[:,3].max(),
          port=min(port),up=r[:,4,1].min(),ortho=orth,cm_residual=cmerr,
          checks=checks,valid=all(checks.values()),**m.info())
    return info,sample
