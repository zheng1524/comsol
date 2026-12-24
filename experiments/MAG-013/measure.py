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
    cells,grad,l,hg,N,w,pr,mass,K,local,mb,I,MU=A
    f=np.zeros_like(x);normal=np.zeros(len(x))
    elastic(x,v,cells,grad,l,hg,N,w,pr,field,f,normal)
    for j in range(2):bonds(x,v,r[j],K[j],local[j],I[j],field,f,j==0)
    vel=v[:,1]+DT*(f[:,1]/mass-gravity)
    if not EXPLICIT:
        for i in range(len(x)):vel[i]+=normal_impulse(vel[i],DT*normal[i]/mass[i])
    damp=1-.65*vel/np.sqrt(.03**2+vel**2)
    patches=np.zeros((17,4))
    length=np.zeros(16)
    slipmap=np.zeros((17,4,4))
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
                vx=0.;vz=0.
                for j in range(8):
                    vx+=N[i,j]*v[cells[e,j],0]
                    vz+=N[i,j]*v[cells[e,j],2]
                slipmap[px[u],pz[u],0]+=p*vx
                slipmap[px[u],pz[u],1]+=p*vz
                slipmap[px[u],pz[u],2]+=p*abs(vx)
                slipmap[px[u],pz[u],3]+=p*abs(vz)
    return damp*normal,patches,length,slipmap

