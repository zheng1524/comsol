"""Four pre-defined, independent perturbations of U0. No score-based selection."""
from concurrent.futures import ThreadPoolExecutor
import copy,time
import numpy as np
from mapping import read,put,OUT,SEEDS,centers,Grid,parts
from boundary import conservation,check,retract,materials,TARGET
from trials import trial

def directions():
    g=SEEDS["U0"]
    c=centers(g)
    C=conservation('U0')
    vecs={}
    # Local exchange of equal first-order amounts. The side probe is on
    # +Z only so reflection symmetry does not force a zero derivative.
    for label,points in [('gel',[(11,.2,0),(35,11,0)]),('side',[(8,6,7),(39,6,7)])]:
        a,b=[np.argmin(np.linalg.norm(c-p,axis=1)) for p in points]
        v=np.zeros(989)
        v[a]=1.;v[b]=-C[0,a]/C[0,b]
        vecs[label]=v/max(abs(v))
    v=np.zeros(989)
    v[931:983]=np.random.default_rng(9009).uniform(-1,1,52)
    v[[931,932,957,958]]=0.
    v-=C[1]*(v@C[1])/(C[1]@C[1])
    vecs['mmc']=v/max(abs(v))
    v=np.zeros(989)
    v[-6:]=[.32,.68,-.42,.034,.05,-.055]
    vecs['pose']=v
    return vecs

def test():
    saved=OUT/'directions.json'
    if saved.exists() and all(r['state']=='ok' for r in read(saved)['checks']):
        print('Reusing existing paired direction checks.')
        return
    start=time.perf_counter()
    name='U0'
    g=np.array(read(OUT/'gradients/U0_0.json')['g'])
    m=Grid(name)
    def run(item):
        tag,x=item
        return trial(copy.copy(m),tag,parts(x))
    data=[]
    todo=directions()
    for h in [.002,.001]:
        jobs=[];row=[]
        for label,v in todo.items():
            # The derivative includes the volume corrections (same map on both sides).
            def tangent(e):
                return (retract(name,v*e,tol=2e-8)-retract(name,-v*e,tol=2e-8))/(2*e)
            d=tangent(h/10)
            r=dict(group=label,h=h,adjoint=g@d,tangent_change=np.linalg.norm(d-tangent(h/5)),raw=v,tangent=d)
            tags=[]
            for sign in [1,-1]:
                tag=f'fd_{label}_{int(h*1000)}'+('p' if sign==1 else 'm')
                u=retract(name,sign*h*v,tol=2.e-8)
                cert=check(name,u,False)
                assert cert['feasible'] and max(abs(materials(name,parts(u),.36)-TARGET))<2e-6
                r[tag]=cert
                tags.append(tag);jobs.append((tag,u))
            r['tags']=tags
            row.append(r)
        if h==.002:jobs.append(('U0_repeat',np.zeros(989)))
        if len(list((OUT/'runs').glob("*.json")))+sum(not (OUT/'runs'/(t+'.json')).exists() for t,_ in jobs)>14:
            print('Out of diagnostic slots, retain four proposals and the refined pair.')
            break
        with ThreadPoolExecutor(max_workers=3) as pool:
            scores={r['tag']:r['J'] for r in pool.map(run,jobs)}
        if h==.002:
            repeat=abs(scores['U0_repeat']-read(OUT/'runs/U0_0.json')['J'])
            noise=max(1e-8,10*repeat)
        redo={}
        for r in row:
            a,b=[scores[t] for t in r["tags"]]
            fd=(a-b)/(2*h)
            ag=r['adjoint']
            err=abs(fd-ag)/max(1e-12,abs(fd),abs(ag))
            outcome='weak' if max(abs(a-b),abs(2*h*ag))<=10*noise else ('ok' if fd*ag>0 and err<=.2 else 'mismatch')
            r.update(fd=fd,error=err,signal=a-b,state=outcome)
            print(r["group"],fd,ag,err,outcome,flush=True)
            if outcome=='mismatch':redo[r['group']]=todo[r['group']]
            data.append(r)
        put(OUT/'directions.json',dict(wall_s=time.perf_counter()-start,repeat=repeat,noise=noise,checks=data))
        if not redo:break
        todo=redo
if __name__=='__main__':test()
