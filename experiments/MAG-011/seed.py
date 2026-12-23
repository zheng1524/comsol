"""Geometry only. The complete specification is sampled once before any screening."""
from solid import *
from scipy.special import gamma
from collections import Counter
from concurrent.futures import ThreadPoolExecutor

def sample(seed,K):
    r=np.random.default_rng(int(seed))
    length=r.uniform(91.0,98.8)
    alloc=350+(2800-350*K)*r.dirichlet(np.full(K,1.5))
    items=[]
    for vl in alloc:
        power=r.uniform(2.35,3.3)
        ratio=r.uniform(1.55,5.95)
        zratio=r.uniform(1.17,1.95)
        unit=8*gamma(1+1/power)**3/gamma(1+3/power)
        ry=min((vl/(ratio*zratio*unit))**(1/3),r.uniform(4.55,5.45))
        rz=min(ry*zratio,r.uniform(6.2,7.85))
        rx=vl/(unit*ry*rz)
        a=r.uniform(-1,1)*min(.53,2.3/rx)
        items.append(dict(target=vl,radii=[rx,ry,rz],aspect=ratio,angle=a,p=power,
                       features=np.c_[r.normal(size=(5,3))*[rx,ry,rz],r.uniform(5,15,5),r.normal(size=5)]))
    # Random permutation and slack. Some draws intentionally use independent X positions.
    half=np.array([9]+[q['radii'][0] for q in items])
    order=r.permutation(K+1)
    gaps=np.r_[2.35,[2.6]*K,2.35]
    spare=length-sum(2*half)-sum(gaps)
    gaps+=spare*r.dirichlet(np.full(K+2,1.3))
    xs=np.empty(K+1)
    xs[order]=50-length/2+np.cumsum(2*half[order]+gaps[:-1])-half[order]
    independent=bool(r.random()<.13)
    if independent:xs=50+(r.random(K+1)-.5)*(length-2*half-2.)
    c=np.array([xs[0],r.uniform(6.7,11.3),r.uniform(-1.4,1.4)])
    for u,x in zip(items,xs[1:]):
        u['center']=[x,r.uniform(6.8,11.2),r.uniform(-.95,.95)]
    def grf():
        fields=[]
        for n,a,b in [(r.integers(6,11),(25,50),(5,12)),(r.integers(12,25),(8,22),(2,6))]:
            fields.append(np.column_stack([r.uniform(0,100,n),r.uniform(0,18,n),r.uniform(*a,n),r.uniform(*b,n),r.normal(size=n)]))
        return fields
    return dict(seed=int(seed),K=K,length=length,bay=c,cores=items,loose=independent,
            axis=grf(),section=grf(),width=grf(),width_mean=r.uniform(6.4,8.0),amplitude=r.uniform(1.15,2.65))

def random_field(bases):
    x,y=np.meshgrid(X,Y,indexing='ij')
    v=0
    for bank,weight in zip(bases,[.65,.35]):
        a=sum(w*np.exp(-.5*(((x-x0)/rx)**2+((y-y0)/ry)**2)) for x0,y0,rx,ry,w in bank)
        v+=weight*(a-a.mean())/max(a.std(),.0001)
    return (v-v.mean())/v.std()

def core(u):
    rx,ry,rz=u['radii']
    x,y,z=u['center'];p=u['p']
    a,b=np.cos(u['angle']),np.sin(u['angle'])
    xx=(X-x)[:,None,None];yy=(Y-y)[None,:,None];zz=(Z-z)[None,None,:]
    ll=np.abs((xx*a+yy*b)/rx)**p+np.abs((-xx*b+yy*a)/ry)**p+np.abs(zz/rz)**p
    # Smooth 3-D perturbation restricted in Z to retain a separable casting direction.
    noise=sum(w*np.exp(-.5*((xx-i)**2+(yy-j)**2+(zz-k)**2)/s**2) for i,j,k,s,w in u['features'])
    f=ry*(1-ll**(1/p))+.32*np.tanh(noise)
    shift=brentq(lambda s:volume(f,s)-u['target']-.001,-2.,2.,xtol=1.e-7)
    return f+shift

def initial(q):
    pieces=[core(u) for u in q['cores']]
    c=np.array(q['bay'])
    x=X[:,None];y=Y[None,:]
    xx=abs(x-50)
    axis=9+2.7*np.tanh(random_field(q['axis'])[:,20:21]*.85)
    field=5.2-abs(y-axis)+q['amplitude']*np.tanh(random_field(q['section']))
    width=q['width_mean']+2.65*np.tanh(random_field(q['width']))
    # Project by augmenting only the neighbourhood of the randomly placed inserts.
    # Bound the case, then take a sagittal dilation of the magnet projections.
    keep=np.minimum(9+1.65-abs(x-c[0]),3.25+1.65-abs(y-c[1]))
    reach=6.5+abs(c[2])+1.65-np.maximum(0,abs(x-c[0])-10.65)*.48
    for a in pieces:
        mask=a.max(2)>0
        outer=nd.distance_transform_edt(~mask)*H
        keep=np.maximum(keep,2.02-outer)
        zmax=np.max(np.where(a>0,abs(Z),0),axis=(1,2))
        ext=np.max(zmax[None,:]+2.06-.45*np.maximum(0,abs(X[None,:]-x)-2.1),axis=1)
        reach=np.maximum(reach,ext[:,None])
    end=q['length']/2-xx
    def envelope(z):
        section=np.minimum(np.minimum(end,8.53-abs(y-9)),np.maximum(keep,field+z))
        b=np.clip(np.maximum(width+.32*z,reach),3.4,11.46)
        return np.minimum(section[:,:,None],b[:,:,None]-abs(Z))
    def err(s):
        f=envelope(s)
        return volume(f)-window(f,c,n=12)[0]-DIM.prod()-13200
    if 'threshold' in q:return [envelope(q['threshold']),*pieces],q['threshold']
    lo,hi=err(-7),err(7)
    val=-7. if lo>0 else (7. if hi<0 else brentq(err,-7,7,xtol=.00015))
    return [envelope(val),*pieces],val

def base(q):
    return initial(q)[0]

def generate(args):
    k,i,seed=args
    tag='K%d_%03d'%(k,i)
    p=OUT/'seeds'/(tag+'.json')
    if p.exists():return read(p)
    spec=sample(seed,k)
    try:
        fields,offset=initial(spec)
        record=inspect(fields,spec['bay'])
        record['threshold']=offset
        if record['feasible']:
            record['centroids']=[XYZ[(a>0).ravel()].mean(0) for a in fields]
            record['thickness_curve']=np.max((fields[0]>0).sum(1),axis=1)*H
            record['width_curve']=np.max((fields[0]>0).sum(2),axis=1)*H
    except ValueError as ex:
        record=dict(feasible=False,reason='projection',detail=str(ex))
    result=dict(tag=tag,number=i,extra=i>=64,spec=spec,check=record)
    put(p,result)
    return result

def population():
    seeds=np.random.SeedSequence(S['seed']).spawn(384)
    rows=[]
    with ThreadPoolExecutor(2) as pool:
        for k in range(1,4):
            for b in range(2):
                args=[(k,i,int(seeds[128*(k-1)+i].generate_state(1)[0])) for i in range(64*b,64*(b+1))]
                a=list(pool.map(generate,args))
                rows+=a
                log(k,b,Counter(z['check']['reason'] for z in a))
                if sum(r['check']['feasible'] for r in a)>=4:break
    put(OUT/'population.json',[dict(tag=r['tag'],K=r['spec']['K'],seed=r['spec']['seed'],extra=r['extra'],
                        feasible=r['check']['feasible'],reason=r['check']['reason']) for r in rows])
if __name__=='__main__':population()
