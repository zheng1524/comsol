"""No dynamics or magnetic score enters medoid / farthest sampling."""
from seed import *
def fetch(tag):
    r=read(OUT/'seeds'/(tag+'.json'))
    return dict(r['spec'],threshold=r['check']['threshold'])
def indicators(tag):
    dest=LOC/(tag+'_bits.npz')
    if not dest.exists():
        fields=base(fetch(tag))
        # Align by the centroid of the filled 0.5 mm body occupancy, preserve axes and scale.
        center=XYZ[(fields[0]>0).ravel()].mean(0)
        basep=grid([np.arange(-66,66,.75),np.arange(-13,13,.75),np.arange(-13,13,.75)])+center
        inside=((basep>=LO)&(basep<=HI)).all(1)
        iw=simplex(basep[inside])
        z=np.zeros((2,len(basep)),bool)
        z[0,inside]=interp(fields[0],iw=iw)>0
        z[1,inside]=np.maximum.reduce([interp(f,iw=iw) for f in fields[1:]])>0
        pack(dest,bits=np.packbits(z,axis=1),center=center)
    return load(dest)['bits']
def select(rows,k):
    tags=[r['tag'] for r in rows if r['K']==k and r['feasible']]
    n=len(tags)
    if not n:return dict(tags=[],chosen=[],angles=[])
    bits=np.stack([indicators(t) for t in tags])
    counts=np.bitwise_count(bits).sum(2)
    dist=np.array([np.bitwise_count(a^bits).sum(2)/(counts+v) for a,v in zip(bits,counts)])
    D=dist.mean(2)
    keep=[int(D.mean(0).argmin())]
    while len(keep)<min(4,n):
        score=D[keep].min(0);score[keep]=-1
        keep.append(int(score.argmax()))
    chosen=[tags[j] for j in keep]
    r=np.random.default_rng([S['seed'],k,11])
    a=[]
    for i,t in enumerate(chosen):
        if k==1:theta=[r.uniform(i*90,(i+1)*90)]
        elif k==2:
            z=r.uniform(0,360)
            theta=[z,(z+r.choice([-1,1])*r.uniform(i*45,(i+1)*45))%360]
        else:theta=r.uniform(0,360,3).tolist()
        a.append(theta)
        p=OUT/'designs'/(t+'.json')
        spec=fetch(t)
        data=dict(tag=t,seed=t,spec=spec,angles=theta,steps=[])
        if p.exists():assert digest(data)==digest(read(p))
        else:put(p,data)
    summary=[]
    for A in dist.transpose(2,0,1):
        values=A[np.triu_indices(n,1)]
        nn=(A+np.eye(n)*2).min(0)
        pair=np.argwhere(np.triu(A<1e-12,1))
        summary.append(dict(q=np.quantile(values,[.25,.5,.75]) if n>1 else None,nearest=nn if n>1 else [],
            duplicates=[[tags[i],tags[j]] for i,j in pair]))
    pack(OUT/f'D{k}.npz',body=dist[:,:,0],core=dist[:,:,1])
    log(k,len(tags),chosen,[s['q'] for s in summary])
    return dict(tags=tags,chosen=chosen,angles=a,stats=summary)
def main():
    p=OUT/'selection.json'
    if not p.exists():
        a=read(OUT/'population.json')
        put(p,{str(k):select(a,k) for k in (1,2,3)})
if __name__=='__main__':main()
