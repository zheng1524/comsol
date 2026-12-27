"""Post-freeze solid intersection audit. No dynamics and no change to the frozen directions."""
from shape import *

def clipped(t,k):
    # Each row is a tetra with x,y,z and two piecewise-affine level set values.
    n=(t[:,:,k]>0).sum(1)
    if np.any(n==4):yield t[n==4]
    for count in (1,2,3):
        v=t[n==count]
        if not len(v):continue
        a,b,c,d=v[np.arange(len(v))[:,None],np.argsort(-v[:,:,k],axis=1)].transpose(1,0,2)
        def cut(p,q):
            h=(p[:,k]/(p[:,k]-q[:,k]))[:,None]
            return p+h*(q-p)
        if count==1:
            yield np.stack((a,cut(a,b),cut(a,c),cut(a,d)),axis=1)
            continue
        if count==2:
            a,b,c,d,e,f=a,cut(a,c),cut(a,d),b,cut(b,c),cut(b,d)
        else:a,b,c,d,e,f=a,b,c,cut(a,d),cut(b,d),cut(c,d)
        for piece in [(a,b,c,d),(d,b,c,f),(d,b,e,f)]:yield np.stack(piece,axis=1)

def moments(t):
    e=t[:,1:,:3]-t[:,0:1,:3]
    dv=abs(np.einsum('ij,ij->i',np.cross(e[:,0],e[:,1]),e[:,2]))/6
    return np.r_[dv.sum(),dv@t[:,:,:3].mean(1)]

def difference(new,old):
    # Exact PL region [new>0] intersect [old<0], split using the same six tetrahedra.
    h=np.array([SH[1]*SH[2],SH[2],1])
    base=np.arange(new.size,dtype='i4').reshape(SH)[:-1,:-1,:-1].ravel()
    a=np.zeros(len(base),bool);b=a.copy()
    for k in corner@h:
        a|=new.ravel()[base+k]>0;b|=old.ravel()[base+k]<0
    starts=base[a&b]
    vals=np.column_stack((XYZ,new.ravel(),-old.ravel()))
    out=np.zeros(4)
    for perm in permutations(h):
        ids=starts[:,None]+np.r_[0,np.cumsum(perm)]
        for pos in clipped(vals[ids],3):
            for part in clipped(pos,4):out+=moments(part)
    return out
