"""Physical metric, active half-space corrections and post-step volume retraction."""
import time
from concurrent.futures import ThreadPoolExecutor
import numpy as np
from scipy.linalg import cho_factor,cho_solve
from mapping import (Grid,parts,flat,SEEDS,OUT,put,read,bernstein,kernel,bay,DIMS)
from tangent import metric,displacement
from boundary import (conservation,check,materials,retract,skin,refskin,distance,core_distance,TARGET)
from trials import trial,qload,gradient

def cuts(name,d):
    """Return violated gaps with local outward normals; final check is independent."""
    g=SEEDS[name];q=parts(d)
    ref,_,face=refskin(name,.50)
    p=skin(g,ref,q['body'])
    a=ref[:,0]
    from mapping import rows
    r=rows(g)
    s=np.interp(a,r[:,0],np.r_[-1,np.zeros(len(r)-2),1])
    jac=np.c_[s,ref[:,1:]]
    sl=np.ptp(p,axis=0)
    if sl[2]>15.995:
        j,h=p[:,2].argmax(),p[:,2].argmin()
        row=np.zeros(989)
        row[:931]=kernel(p[[j,h]],g).T@np.array([-jac[j,2],jac[h,2]])
        yield row,sl[2]-15.99,'width'
    for i in range(3):
        # Focus the continuous-surface distance search on the nearest feature.
        if i<2:
            key=('plus','minus')[i]
            poly=np.asarray(g['cores'][i])
            mask=(p[:,0]>poly[0,0]-2)&(p[:,0]<poly[1,0]+2)
        else:mask=np.ones(len(p),bool)
        dist=distance(p[mask],g,q,i)
        if min(dist)>1.017:continue
        j=np.flatnonzero(mask)[dist.argmin()]
        v=p[j:j+1]
        row=np.zeros(989)
        if i<2:
            st,n=core_distance(v,g,i,q[key],True)
            n=n[0]/np.linalg.norm(n)
            nx,ny,nz=n
            row[931+i*26:957+i*26]=-np.r_[nx*(1-st),nx*st,
                 (np.array([ny,nz,abs(ny),abs(nz)])[:,None]*bernstein(st)).ravel()]
        else:
            c,Q,dQ=bay(g,q['pose'])
            local=(v[0]-c)@Q
            point=np.clip(local,-DIMS/2,DIMS/2)
            n=v[0]-c-Q@point
            n/=np.linalg.norm(n)
            row[-6:]=-np.r_[n,[n@M@point for M in dQ]]
        row[:931]=kernel(v,g).toarray()[0]*(n@jac[j])
        yield row,1.021-min(dist),('plus','minus','pose')[i]

def project(name,current,g,radius):
    chol=cho_factor(metric(name))
    C=conservation(name)
    P=cho_solve(chol,C.T)
    def direction(h):
        d=cho_solve(chol,h)
        return d-P@np.linalg.solve(C@P,C@d)
    raw=cho_solve(chol,g)
    raw*=radius/max(abs(np.concatenate(displacement(name,raw))))
    d=direction(g)
    d*=radius/max(abs(np.concatenate(displacement(name,d))))
    history=[]
    for _ in range(12):
        viol=list(cuts(name,current+d))
        if not viol:break
        for row,b,label in viol:
            h=direction(row)
            d+=h*b/(row@h)
            history.append([label,b])
    for scale in (.999999999999, .75,.5,.35,.25,.125,.0625,.03125,.015625):
        try:
            y=retract(name,current+d*scale,.24)
            cert=check(name,y,False)
            if not cert["feasible"]:continue
            cert=check(name,y)
            if cert['feasible']:
                cert['mesh_delta_mm3']=materials(name,parts(y),.15)-TARGET
                cert['gel_mm3']=materials(name,parts(y),.24)[0]-sum(cert["core_vol_mm3"])
                return y,dict(raw=raw,after_planes=d,active=history,scale=scale,certificate=cert)
        except ValueError as e:
            history.append([str(e),scale])
    raise ValueError('no feasible retraction')

def search(name,count):
    model=Grid(name)
    initial=base=name+'_0'
    noise=read(OUT/'directions.json')['noise']
    radius=.17
    for k in range(1,count+1):
        tag=f'{name}_{k}'
        saved=OUT/'updates'/(tag+'.json')
        if saved.exists():
            info=read(saved)
            base=tag if info['accept'] else base
            radius=info['next_radius']
            continue
        current=flat(qload(OUT/'designs'/(base+'.json')))
        g=gradient(model,base)
        cand,rec=project(name,current,g,radius)
        print('feasible',tag,rec['certificate']['cover_mm'],rec['scale'],g@(cand-current),flush=True)
        score0=read(OUT/'runs'/(base+'.json'))['J']
        run=trial(model,tag,parts(cand))
        delta=run['J']-score0
        valid=(run['det_min']>.5 and run['det_max']<1.6 and run['min_rigid_vertical']>0
               and run['occupied_pen_mm']<.25 and run['min_port_center_mm']>0)
        accept=bool(valid and delta>noise)
        radius=radius if accept else .5*radius
        rec.update(base=base,tag=tag,actual=cand-current,predicted=g@(cand-current),
            J0=score0,J=run['J'],delta=delta,noise=noise,accept=accept,next_radius=radius,
            reason='feasible_gain' if accept else ('physical_screen' if not valid else 'no_gain_over_noise'))
        put(saved,rec)
        print('decision',tag,delta,accept,flush=True)
        if accept:base=tag
    return base

def optimize():
    t=time.perf_counter()
    if not (OUT/'chosen.json').exists():
        with ThreadPoolExecutor(max_workers=2) as pool:
            h=pool.submit(search,'H12p',1)
            u=search('U0',3)
            pick=dict(U0=u,H12p=h.result())
        pick['comparison']=u if u!='U0_0' else 'U0_1'
        pick['wall_s']=time.perf_counter()-t
        put(OUT/'chosen.json',pick)
    pick=read(OUT/'chosen.json')
    # Paired refinement only after all decisions are frozen.
    t=time.perf_counter()
    def refined(tag):
        model=Grid('U0','dense')
        return trial(model,tag+'_dense',qload(OUT/'designs'/(tag+'.json')))
    with ThreadPoolExecutor(max_workers=2) as pool:
        a,b=pool.map(refined,['U0_0',pick['comparison']])
    if not (OUT/'refinement.json').exists():
        put(OUT/'refinement.json',dict(first=a['tag'],last=b['tag'],delta=b['J']-a['J'],wall_s=time.perf_counter()-t))
if __name__=='__main__':optimize()
