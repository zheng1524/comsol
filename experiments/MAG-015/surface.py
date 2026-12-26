from solid import *
from itertools import combinations
def deriv(f):return np.gradient(f,H)
def surface_displacement(f,new,p):
    # Newton projection onto the new piecewise affine zero set using the current tetra gradient.
    q=p.copy()
    for _ in range(6):
        ij=simplex(np.ascontiguousarray(q))
        val=interp(new,iw=ij)
        if max(abs(val))<2e-7:break
        delta=np.diff(new.ravel()[ij[0]],axis=1)/H
        axes=np.diff(ij[0],axis=1)
        grad=np.column_stack([np.sum(delta*(axes==s),axis=1) for s in (SH[1]*SH[2],SH[2],1)])
        q-=grad*(val/np.maximum(np.sum(grad*grad,1),.05))[:,None]
    return np.linalg.norm(q-p,axis=1)*np.sign(interp(new,p))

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
