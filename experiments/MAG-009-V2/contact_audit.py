"""Post hoc check of the smoothed wall against the transported physical surface."""
import numpy as np
from scipy.sparse import csr_matrix
from mapping import OUT,SEEDS,read,put,DIMS,xyzgrid,Grid,zero
from boundary import refskin,skin
from trials import qload,WORK
from implicit_reference import package
from mechanics import EPS

def transfer(X,p):
    counts=np.array([len(np.unique(x)) for x in X.T])
    cells=(p-X[0])*(counts-1)/(X[-1]-X[0])
    assert cells.min()>=0 and np.all(cells<counts-1)
    base=cells.astype(int)
    r=cells[:,None]-base[:,None]
    corners=xyzgrid([[0,1]]*3)
    ids=np.ravel_multi_index((base[:,None]+corners).transpose(2,0,1),counts)
    v=np.where(corners,r,1-r).prod(2)
    A=csr_matrix((v.ravel(),ids.ravel(),8*np.arange(len(p)+1)),shape=(len(p),len(X)))
    assert np.max(abs(A@X-p))<1.e-10
    return A

def surface(tag):
    name=tag.split('_')[0]
    q=qload(OUT/'designs'/(tag+'.json'))
    g=SEEDS[name]
    ref,_,face=refskin(name,.20)
    p=skin(g,ref[face==0],q['body'])
    p=p[package(p,g,q['pose'])[1]<0]
    with np.load(OUT/'tracks'/(tag+'.npz')) as d:
        A=transfer(d['nodes'],p)
        height=p[:,1,None]+d['offset'][1]+.001*(A@d['displacement'][:,:,1].astype('f8').T)
        R=d['R']
        case=R[:,0,1]-np.abs(R[:,4])@(DIMS/2)
    return dict(points=len(p),min_all=height.min(),min_scored=height[:,80:].min(),
                highest_frame_min_scored=height[:,80:].min(0).max(),min_case=case.min())

def state(tag,m):
    with np.load(OUT/'tracks'/(tag+'.npz')) as d:
        # Half a micron rounding error on displacement. Classify only robust
        # switches in the compact-support branch, separately from possible ones.
        y=m.x0[:,1]+.001*d['displacement'][:,:,1].astype('f8')
    z=y[:,m.cells].reshape(-1,8)@m.N.T
    return np.where(z<EPS-.00051,1,np.where(z>EPS+.00051,-1,0)).astype('i1').reshape(len(y),-1)

def full_switches(m,w,tags):
    # All checkpoints before displacement quantization. Process one time
    # block at a time to avoid storing the full sample history.
    X=[]
    for tag in tags:
        with np.load(WORK/(tag+'.npz')) as f:X.append(f['x'][:,:,1].copy())
    total=bulk=scored=0
    max_entry=0.
    for i in range(0,len(X[0]),15):
        a,b=[(x[i:i+15,m.cells]@m.N.T).reshape(-1,len(w))-EPS for x in X]
        hit=(a<0)!=(b<0)
        total+=hit.sum()
        bulk+=hit[:,w].sum()
        scored+=hit[max(0,160-i):,w].sum()
        if hit.any():max_entry=max(max_entry,-a[hit].min(),-b[hit].min())
    return dict(crossings=total,bulk=bulk,bulk_scored=scored,entry_max_mm=max_entry)

if __name__=='__main__':
    budget=read(OUT/'budget.json')
    tab={}
    for key in ('baseline','proposal','refinement','regularization'):
        for t in budget['groups'][key]:
            tab[t]=surface(t)
            print(t,tab[t],flush=True)
    m=Grid('U0').design(zero(SEEDS['U0']))
    w=m.W.ravel()>.5*m.dv
    results={}; exact={}
    for r in read(OUT/'directions.json')['checks']:
        a,b=[state(t,m) for t in r['tags']]
        change=(a*b==-1)
        results[r['group']]=dict(any_weight_crossings=change.sum(),seed_bulk_crossings=change[:,w].sum(),
            seed_bulk_scored=change[80:,w].sum(),near_threshold=np.count_nonzero(a*b==0))
        if all((WORK/(t+'.npz')).exists() for t in r['tags']):
            exact[r['group']]=full_switches(m,w,r['tags'])
    if exact:
        print('full checkpoints',exact)
        put(OUT/'wall_switches_40.json',exact)
    print(results)
    put(OUT/'wall.json',dict(pitch_mm=.2,frames_per_cycle=20,heights_mm=tab,switches=results))
