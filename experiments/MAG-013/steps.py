"""Tangent metric, block contributions, and prospective plans on the parent fields."""
from reverse import *
from shape import *
from itertools import combinations
PLAN=OUT/'plans'
def dot(g,d):return float(np.vdot(g,d))
def area_samples(f):
    p=edge(f)
    n=np.stack([interp(x,p) for x in deriv(f)],axis=1)
    # Axis crossings sample with density proportional to ||n_unit||_1 / H^2.
    areas=H**2*np.linalg.norm(n,axis=1)/np.maximum(abs(n).sum(1),1e-12)
    return p,areas
def sizes(f,t):
    out=[];a=b=0.
    for u,v in zip(f,t):
        p,w=area_samples(u);q,z=area_samples(v)
        d=surface_displacement(u,v,p);e=surface_displacement(v,u,q)
        area=w.sum()+z.sum()
        sq=w@d**2+z@e**2
        out.append(dict(area=area/2,rms=np.sqrt(sq/area),peak=max(abs(d).max(),abs(e).max()),mean=w@d/w.sum(),
                        add_mm3=volume(v)-volume(u)))
        a+=sq;b+=area
    return np.sqrt(a/b),out

def project(x,rows,bounds):
    """Euclidean projection onto at most three halfspaces in area coordinates."""
    if not len(rows):return x,dict(correction=0.,active=[])
    A=np.stack(rows);n=np.linalg.norm(A,axis=1)
    assert np.all(n>0)
    A/=n[:,None];b=np.array(bounds)/n
    for j in range(len(A)+1):
        for subset in combinations(range(len(A)),j):
            mask=list(subset);q=A[mask,:]
            lm=np.linalg.lstsq(q@q.T,q@x-b[mask],rcond=1.e-12)[0]
            v=x-q.T@lm
            if np.all(lm>=-1e-10) and np.all(A@v<=b+1e-9):
                return v,dict(correction=np.linalg.norm(v-x)/np.linalg.norm(x),active=mask,multipliers=lm)
    raise ValueError('KKT failure')

def data(tag):
    t=trajectory(tag);z,f=fields(tag)
    patch=patch_mask(dict(first=160,mass=t['mass'],patch=t['patch'][160:]),np.array(z['Q'][1]))
    b=make_basis(f,z['Q'][1],patch['chosen'])
    # Freeze aperture outline, fixed body cutouts and a smooth neighbourhood of the channel.
    g=np.maximum(0,abs(X[:,None]-b.c[0])-3)
    h=np.maximum(0,abs(Z[None,:]-b.c[2])-4)
    b.guard*=np.clip((np.hypot(g,h)[:,None,:]-.5)/1.,0,1)
    for k,(i,w) in b.weights.items():
        if not i:b.weights[k]=(i,w*np.clip((np.hypot(g,h)[:,None,:]-.5)/1.,0,1))
    return z,b,patch

class Space:
    def __init__(self,tag,gs,only=None):
        self.tag=tag;self.gs=gs
        self.z,self.b,self.patch=data(tag)
        b=self.b;self.f=b.fields
        self.keys=[k for k in b.weights if only is None or k in only]
        self.names=list(gs)
        delta=volume_fields(b)
        v={k:b.pull(k,delta[b.weights[k][0]]) for k in self.keys}
        self.weights={k:np.sqrt(a+(5. if k.startswith('core') else 8.)) for k,a in v.items()}
        self.raw={k:np.stack([b.pull(k,g[b.weights[k][0]]) for g in gs.values()]) for k in self.keys}
        self.vol=v
        self.G=np.stack([self.tangent(self.vec({k:a[i]/self.weights[k] for k,a in self.raw.items()})) for i in range(len(gs))])
        norm=np.linalg.norm(self.G,axis=1)
        g=self.G/norm.clip(1e-30)[:,None]
        self.info=dict(parent=tag,keys=self.keys,columns=self.names,norm=norm,cosines=g@g.T,selection=self.patch,
                       block_norm={k:np.linalg.norm((a/self.weights[k]).reshape(len(gs),-1),axis=1) for k,a in self.raw.items()})
    def vec(self,d):return np.concatenate([d[k].ravel() for k in self.keys])
    def tangent(self,x):
        for c in (0,1):
            v=self.vec({k:(int(k.startswith('core'))==c)*a/self.weights[k] for k,a in self.vol.items()})
            x=x-v*(x@v)/max(v@v,1e-18)
        return x
    def controls(self,x):
        q={};i=0
        for k,w in self.weights.items():
            q[k]=x[i:i+w.size].reshape(w.shape)/w;i+=w.size
        assert i==len(x)
        return q
    def actual(self,t):
        delta=np.array(t)-np.array(self.f)
        return np.array([dot(g,delta) for g in self.gs.values()])
    def direction(self,kind):
        x=self.G[0]/np.linalg.norm(self.G[0])
        if kind!='C':return x,{}
        # A single parameter binds two smooth loaded shoulders with opposite volume changes.
        k='local';b=self.b
        centers=np.arange(X[0]-6,X[-1]+12,6)[:,None]
        def ridge(p):return np.broadcast_to(np.exp(-.5*((centers-p)/4.5)**2),self.weights[k].shape)
        a,c=ridge(69),ridge(81)
        ratio=dot(a,self.vol[k])/dot(c,self.vol[k])
        shape=a-ratio*c
        s=self.vec({j:w*shape if j==k else np.zeros_like(w) for j,w in self.weights.items()})
        s=self.tangent(s);s/=np.linalg.norm(s)
        # Preset, not a fit after the trial. Choose the orientation from the derivative.
        sign=1 if s@self.G[0]>=0 else -1
        meta=dict(centers_mm=[69,81],width_mm=4.5,balance=ratio,sign=sign,unit_slope=self.G@s,
                  assumption='Q3 contact share in reference bins 11-12 rises at the expense of bins 13-14 for positive sign, reverse for negative. Predict smaller Q3 loss and larger D.',
                  blend='add 0.65 unit of signed mode to 1 unit of full D in area coordinates, prior to risk projection')
        return x+.65*s*sign,meta

    def plan(self,kind,verified=(),target=.022):
        tag=self.tag+'_'+kind
        dest=PLAN/(tag+'.json')
        if dest.exists():return read(dest)
        x,mode=self.direction(kind)
        f=self.f;b=self.b
        baseline=np.array(result(self.tag)['outputs'])
        limits=frozen()['guard']
        risks=[i for i,n in enumerate(self.names) if n in verified and i!=0]
        rows=[self.G[i] for i in risks]
        bounds=[max(0.,limits[i]-baseline[i]) for i in risks]
        if kind=='B':
            A=read(PLAN/(self.tag+'_A.json'))
            if not any(baseline[i]>=limits[i] or baseline[i]+A['prediction'][i]>=limits[i] for i in risks):
                put(dest,dict(alias=self.tag+'_A',reason='no validated risk reached its trigger',registered=now()))
                return read(dest)
        scale=1.;attempts=[]
        # Fit magnitude by geometry only. No trajectory or performance feedback.
        for it in range(7):
            y,kkt=project(x*scale,rows,bounds)
            q=self.controls(y)
            t,repair=apply(b,q)
            geo=inspect(t,self.z['Q']);ids=correspondence(f,t)
            entry=dict(scale=scale,repair=repair,geometry=geo['reason'],matched=ids['matched'])
            attempts.append(entry)
            if not geo['ok'] or not ids['matched']:
                scale*=.75;target*=.85
                continue
            rms,stats=sizes(f,t)
            peak=max(a['peak'] for a in stats)
            entry.update(rms=rms,peak=peak)
            if peak>.2000001:
                scale*=.195/peak;target=min(target,rms*.195/peak)
                continue
            if abs(rms-target)>.00020 and it<6:
                scale*=target/rms;continue
            direct=self.actual(t)
            parts={k:np.array([dot(u,q[k]) for u in gs]) for k,gs in self.raw.items()}
            parts['repair']=direct-sum(parts.values())
            rec=dict(id=tag,base=self.tag,variant=kind,space=self.info,attempts=attempts,geometry=geo,mapping=ids,surface=stats,rms=rms,
                   prediction=direct,parts=parts,control_linear=self.G@y,mode=mode,repair=repair,limits=limits,projected=risks,kkt=kkt,
                   projection_residual=[direct[i]-u for i,u in zip(risks,bounds)],
                   source=hashes(f),target=hashes(t),registered=now())
            save(tag,self.z,t,self.tag)
            pack(PLAN/(tag+'.npz'),**q)
            put(dest,rec)
            log('registered',tag,'rms',rms,'prediction',direct,'controls',kkt)
            return read(dest)
        put(PLAN/(tag+'_failure.json'),dict(attempts=attempts))
        raise RuntimeError('geometry '+tag)

