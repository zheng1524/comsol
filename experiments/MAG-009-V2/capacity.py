"""Static geometry checks and spectra. No dynamics, no regression or candidate ranking."""
import time
import numpy as np
import scipy.linalg as la
from scipy import sparse as sp
from mapping import (ROOT,SEEDS,parts,zero,Grid,RATE,core_field,housing,blend,raw_vjp,
                     bay,rows,OUT,read,put)
from boundary import (conservation,check,retract,skin,component_xyz,
                      materials,TARGET)
from tangent import metric_data,displacement
from directions import directions

# One angle unit is 0.1 rad at a 10 mm lever. Projection is Euclidean
# in these scaled coordinates. The search itself uses the area metric.
SCALE=np.r_[np.ones(986),np.full(3,.1)]
THRESH=[.01,.001,.0001]

def gather(G):
    return [np.count_nonzero(G>t*G[-1]) for t in THRESH]

def spectrum(M,Z,store):
    # Z: orthonormal basis for linearized, volume-preserving variations.
    s=la.eigvalsh(M,driver='evd').clip(0)**.5
    vals,U=la.eigh(Z.T@M@Z,driver='evd')
    t=vals.clip(0)**.5
    store.update(before=gather(s),after=gather(t),stable_rank=(t@t)/t[-1]**2,
                 singular_values_normalized=(t[::-1]/t[-1]).round(9),top=t[-1])
    return Z@U[:,t>t[-1]*.001]

def exposure(p,grid):
    # Exact Jacobian Gram matrix without materializing a dense N x 989 array.
    a=grid
    e,_,_,_,_=a.f
    dp,dm=[core_field(a.P,a.g,i,p[k],True) for i,k in enumerate(('plus','minus'))]
    db,dt=housing(a.P,a.g,p['pose'],True)
    K=a.K
    L=sp.csr_matrix((np.full(len(e),1/a.np),np.arange(len(e)),
                    np.arange(0,len(e)+1,a.np)),shape=(len(a.cells),len(e)))
    point=np.zeros((989,989)); cell=point.copy()
    ss=np.zeros(len(e)); sR=np.zeros((len(e),58))
    for i in range(4):
        u,v,w,b,t=raw_vjp(a.f,np.broadcast_to(np.eye(4)[i],(len(e),4)))
        h=u*RATE*e*(1-e)
        A=np.c_[v[:,None]*dp,w[:,None]*dm,b[:,None]*db+t[:,None]*dt]
        ss+=h*h
        sR+=h[:,None]*A
        point[931:,931:]+=A.T@A
        D=np.column_stack(((L@K.multiply(h[:,None])).toarray(),L@A))
        cell+=D.T@D
    point[:931,:931]=(K.T@K.multiply(ss[:,None])).toarray()
    point[:931,931:]=K.T@sR
    point[931:,:931]=point[:931,931:].T
    return point/len(e),cell/len(a.cells)

def rank(name):
    p=zero(SEEDS[name])
    grid=Grid(name).design(p)
    A=conservation(name)*SCALE
    assert np.linalg.matrix_rank(A)==2
    Z=la.null_space(A)
    tab=dict(nominal=len(A.T),tangent=Z.shape[1],thresholds=THRESH,
             normal={},points={},cells={},coverage={})
    blocks=[];area=0.
    for i,(x,n,w,B) in enumerate(metric_data(name,.64)):
        blocks.append((B.T@B.multiply(w[:,None])).toarray())
        area+=w.sum()
        # Norm of the response to all feasible directions at each triangle.
        part=slice([0,931,957,983][i],[931,957,983,989][i])
        D=B.multiply(SCALE[part][None,:]).tocsr()
        U=la.orth(A.T)[part]
        power=np.array(D.power(2).sum(1)).ravel()-np.sum((D@U)**2,axis=1)
        faces=np.argmax(abs(n),1)*2+(np.take_along_axis(n,abs(n).argmax(1)[:,None],1).ravel()>0)
        for k in range(6):
            mask=faces==k
            if mask.any():
                tab['coverage'][('envelope','plus','minus','box')[i]+'_'+('-X','+X','-Y','+Y','-Z','+Z')[k]]=(
                    w[mask&(power>1e-6)].sum()/w[mask].sum())
    S=la.block_diag(*blocks)/area
    P,C=exposure(p,grid)
    keep=None
    for key,G in zip(('normal','points','cells'),(S,P,C)):
        M=SCALE[:,None]*G*SCALE[None,:]
        V=spectrum(M,Z,tab[key])
        if key=='normal':keep=V
        else:
            sv=la.eigvalsh(keep.T@M@keep).clip(0)**.5
            tab[key]['from_retained_surface']=gather(sv)
        print(name,key,tab[key]['before'],tab[key]['after'],tab[key].get('from_retained_surface'),flush=True)
    return tab

def hard():
    table={}
    for name,old in zip(('U0','H12p','L11p'),('U0','H','L')):
        g=SEEDS[name]
        assert g==read(ROOT.parent/'MAG-007'/'study'/'geometry'/(old+'.json'))
        x=np.zeros(989)
        table[name]=check(name,x)
        assert table[name]['feasible'] and max(abs(materials(name,parts(x))-TARGET))<1.e-7
    y=x.copy()
    y[957:959]=-.10
    trial=table['L11p_left_010']=check('L11p',y)
    if trial['feasible']:x=y
    table['rollback']=bool(not x.any())
    assert table['rollback'] and abs(trial['cover_mm'][1]-.94460185437)<1e-8
    put(OUT/'hard_check.json',table)

def probes():
    name='U0'
    g=SEEDS[name]
    m=Grid(name)
    p=zero(g)
    w0=blend(m.fields(p))
    a=rows(g)
    x=np.linspace(.25,a[-1,0]-.25,250)
    def curve(y,z,q):
        return skin(g,np.column_stack((x,np.full_like(x,y),np.full_like(x,z))),q['body'])
    def height(q):
        return (curve(1,0,q)-curve(-1,0,q))[:,1]
    todo={k:v*.065 for k,v in directions().items() if k in ['gel','side']}
    todo['one_core']=np.zeros(989)
    todo['one_core'][933:939]=[0,.04,.05,-.02,-.05,0]
    todo['turn']=np.zeros(989)
    todo['turn'][-3:]=[.003,-.002,.002]
    report={}
    for key,v in todo.items():
        y=retract(name,v,tol=2e-8)
        q=parts(y)
        dh=height(q)-height(p)
        _,R,_=bay(g,q['pose'])
        cert=check(name,y,False)
        assert cert['feasible']
        s=np.linspace(0,1,101)
        r=np.c_[s,0*s,0*s]
        shift=[component_xyz(g,i,q[k],r)-component_xyz(g,i,p[k],r) for i,k in enumerate(('plus','minus'))]
        change=blend(m.fields(q))-w0
        d=report[key]=dict(min_max_dh_mm=[dh.min(),dh.max()],
            side_z_peak_mm=[abs(curve(0,t,q)[:,2]-curve(0,t,p)[:,2]).max() for t in [-1,1]],
            center_y_range_mm=[np.ptp(t[:,1]) for t in shift],rotation_rad=np.linalg.norm(q['pose'][3:]),
            orthogonality_error=abs(R.T@R-np.eye(3)).max(),peak_phase_change=abs(change).max(0),
            volume_error_mm3=materials(name,q,.36)-TARGET,peak_linear_normal_mm=[abs(u).max() for u in displacement(name,y)])
        assert max(abs(d['volume_error_mm3']))<1e-6 and abs(change).max()>.001
    assert report['gel']['min_max_dh_mm'][0]<-.01 and report['gel']['min_max_dh_mm'][1]>.01
    assert report['side']['side_z_peak_mm'][0]<.001<report['side']['side_z_peak_mm'][1]
    assert report['one_core']['center_y_range_mm'][0]>.01 and report['one_core']['center_y_range_mm'][1]==0
    assert report['turn']['rotation_rad']>.003
    return report

if __name__=='__main__':
    start=time.perf_counter()
    hard()
    diag=probes()
    put(OUT/'probes.json',diag)
    result={name:rank(name) for name in ('U0','H12p')}
    put(OUT/'capacity.json',dict(result,seconds=time.perf_counter()-start))
