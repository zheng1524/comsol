"""Boundary-fitted Q1 mesh of the analytic section. Internal cuts outside the
module footprints are only meshing aids, never material classifiers."""
import numpy as np
from geometry import profiles, modules, audit, RHO, TARGET


def build(z,A=.5,fine=0,mode="robot"):
    if mode=="robot":
        ref=audit(z,A)
        if not ref["feasible"]:
            raise ValueError(ref["reasons"])
        (xb,yb,wb,hb),(xp,yp,wp,hp)=modules(z,A)
        cuts=[0,xb-wb/2,xb+wb/2,12,xp-wp/2,xp+wp/2,24]
        n=[5,5,11,11,4,6] if not fine else [8,8,18,18,6,10]
        x=np.r_[np.concatenate([np.linspace(i,j,k,endpoint=False)
            for i,j,k in zip(cuts,cuts[1:],n)]),24.]
        y,lo,hi,top,_=profiles(z,x,A)
        left=x<=cuts[2]+1e-10
        right=x>=cuts[4]-1e-10
        # Blend the guide lines toward the middle to avoid squeezing webs.
        low=y+.20
        mid=np.minimum(y+1.9,lo-.23)
        for mask,edge,c,h in [(left,cuts[2],yb,hb),(right,cuts[4],yp,hp)]:
            # Exact flat rectangle faces within each entire footprint.
            i=np.flatnonzero(mask)
            low[i]=c-h/2
            mid[i]=c+h/2
            central=~(left|right)
            w=np.maximum(0,1-np.abs(x[central]-edge)/2.)
            low[central]+=w*(c-h/2-low[central])
            mid[central]+=w*(c+h/2-mid[central])
        # Away from the rectangles, keep strictly ordered artificial cuts.
        free=(x<cuts[1])|(x>cuts[5])|(~(left|right))
        low[free]=np.maximum(low[free],y[free]+.16)
        mid[free]=np.minimum(mid[free],lo[free]-.15)
        edges=np.stack([y,low,mid,lo,hi,top])
        ny=[1,4,2,3,1] if not fine else [2,6,3,5,2]
        region=np.repeat(np.arange(6),n)
        sub=np.repeat(np.arange(5),ny)
        kind=np.ones((len(region),len(sub)),int)
        kind[:,sub==3]=2
        for i,label in [(1,3),(4,4)]:
            kind[np.ix_(region==i,sub==1)]=label
    else:
        x=np.linspace(0,8,17)
        edges=np.array([x*0,x*0+(1 if mode=="strip" else 2)])
        ny=[4]
        kind=np.full((len(x)-1,4),2 if mode=="strip" else 3,int)
    if np.min(np.diff(edges,axis=0))<=0:
        raise ValueError("mesh guide crossing")
    levels=np.vstack([np.linspace(a,b,k,endpoint=False) for a,b,k in zip(edges,edges[1:],ny)]+[edges[-1:]])
    xy=np.c_[np.repeat(x,len(levels)),levels.T.flatten()]
    ids=np.arange(len(xy)).reshape(len(x),-1)
    q=np.stack([ids[:-1,:-1],ids[1:,:-1],ids[1:,1:],ids[:-1,1:]],axis=-1).reshape(-1,4)
    return xy,q,kind.ravel(),ids[:,0]


def moments(xy,cells,kind):
    a=xy[cells]
    b=np.roll(a,-1,axis=1)
    cross=a[:,:,0]*b[:,:,1]-a[:,:,1]*b[:,:,0]
    area=cross.sum(1)/2
    if np.min(area)<=0:
        raise ValueError("nonpositive area")
    first=((a+b)*cross[:,:,None]).sum(1)/6
    info={}
    for k,name in enumerate(TARGET,1):
        mask=kind==k
        if mask.any():
            V=3*area[mask].sum()
            info[name]=dict(volume_mm3=float(V),centroid_mm=(3*first[mask].sum(0)/V).tolist(),
                            mass_mg=float(V*RHO[name]*.001))
    return info
