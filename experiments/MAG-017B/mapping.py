"""Material import with a pre-registered structured background. No trajectory solver."""
from geometry import *
from scipy.special import expit,softmax
from scipy.sparse import csr_matrix
NGRID=np.array(S['nominal'])
h=(HI-LO)/NGRID
offset=np.array([0.,S['floor_offset_mm'],0.])
corner=grid([np.arange(2)]*3)
gc=corner[[0,4,2,6,1,5,3,7]]
gp=(1+(2*gc-1)/np.sqrt(3))/2
wt=np.where(gc[None],gp[:,None,:],1-gp[:,None,:])
N=wt.prod(2)
B=N[:,:,None]/wt*(2*gc[None]-1)/h
rate=4.5/S['smooth_mm']
def lattice(name):return OUT/'lattice'/(name[0]+'.npz')
def sample():
    nodes=grid([np.linspace(a,b,k+1) for a,b,k in zip(LO,HI,NGRID)])
    index=grid([np.arange(k) for k in NGRID])
    cells=np.ravel_multi_index((index[:,None]+gc).transpose(2,0,1),NGRID+1)
    t=grid([(np.arange(j)+.5)/j for j in S['quadrature']])
    return nodes,cells,nodes[cells[:,0],None,:]+t[None,:,:]*h
def integrate(v):
    center=(v[0]*v[1][:,None]).sum(0)/v[1].sum()
    p=v[0]-center;Q=p.T@(p*v[1][:,None])
    return center,np.eye(3)*np.trace(Q)-Q
def build(name,freeze=False,probe=None):
    FIXED=lattice(name)
    d,a,r=restore(name)
    if probe is not None:
        assert not freeze
        a=probe
    nodes,cells,P=sample()
    f=interp(a[0],P.reshape(-1,3)).reshape(P.shape[:2])
    score=expit(rate*f).mean(1)
    if freeze:
        # Include small tails that can become active under submillimetre moves.
        ix=np.flatnonzero(score>4.e-7)
        ids=np.unique(cells[ix])
        mask=score[ix]<.012
        if FIXED.exists():
            g=load(FIXED)
            for k,u in [('ix',ix),('ids',ids),('mask',mask)]:np.testing.assert_array_equal(g[k],u)
        else:pack(FIXED,ix=ix,ids=ids,mask=mask)
    g=load(FIXED);ix,ids,mask=[g[k] for k in ('ix','ids','mask')]
    lost=np.delete(score,ix)
    assert lost.max()<4.e-6 and lost.sum()*h.prod()<.01 and score[ix].min()>1e-9
    p=P[ix].reshape(-1,3)
    dv=h.prod()/np.prod(S['quadrature'])
    origin=f[ix].ravel()
    def correct(v,weight,target):
        z=brentq(lambda q:weight@expit(rate*(v+q))*dv-target,-.6,.6,xtol=1.e-12)
        return expit(rate*(v+z)),z
    e,hs=correct(origin,np.ones(len(p)),TARGETS[0])
    bat,pcb=rigid(p,d)
    b,bh=correct(-bat,e,VQ[0]);c,ch=correct(-pcb,e*(1-b),VQ[1])
    shell=e*(1-b)*(1-c)
    phi=np.stack([interp(u,p) for u in a[1:]],axis=1)
    q=np.zeros(2);goal=np.array(read(OUT/'seeds.json')[name[0]]['geometry']['cores'])
    for _ in range(9):
        m=softmax(rate*np.c_[np.zeros(len(p)),phi+q],axis=1)
        v=m[:,1:];vol=shell@v*dv
        if max(abs(vol-goal))<1.e-7:break
        q-=np.linalg.solve(rate*(np.diag(vol)-v.T@(v*shell[:,None])*dv),vol-goal)
    assert max(abs(vol-goal))<1.e-6
    w=np.column_stack([shell[:,None]*m,e*b,e*(1-b)*c])
    assert np.all(w>=0) and np.allclose(w.sum(1),e)
    tile=w.reshape(-1,2,3,2,4,2,3,5)
    octants=tile.mean((2,4,6)).reshape(-1,8,5)
    depth=tile[...,:3].sum(-1).mean((2,6)).transpose(0,1,2,4,3).reshape(-1,8,4)
    np.testing.assert_allclose(depth.mean(-1),octants[:,:,:3].sum(2),atol=1e-11)
    index=grid([np.arange(k) for k in NGRID])[ix]
    oids=np.ravel_multi_index((index[:,None]*2+corner).transpose(2,0,1),NGRID*2)
    tb=np.zeros((int(np.prod(NGRID)*8),10))
    tb[oids,:5]=octants;tb[oids,5:9]=depth;tb[oids,9]=mask[:,None]
    if probe is not None:return tb
    node=nodes[ids]+offset;conn=np.searchsorted(ids,cells[ix])
    co=np.einsum('qi,eik->eqk',N,node[conn])
    si=np.floor(2*(co-LO-offset)/h).astype(int)
    gauss=tb[np.ravel_multi_index(si.transpose(2,0,1),2*NGRID)]
    assert np.all(gauss[:,:,9]==mask[:,None])
    rho=np.r_[1.07,1.876,1.876,np.array(S['rigid_mg'])/VQ]
    weight=gauss[:,:,:5]@rho*h.prod()/8
    mass=np.bincount(conn.ravel(),(weight@N).ravel())
    cm,I=integrate((co.reshape(-1,3),weight.ravel()))
    # Independent high-resolution soft quadrature and exact rotated rigid inertias.
    sw=w[:,:3]@rho[:3]*dv
    center,ref=integrate((np.vstack([p+offset,np.array(d['Q'])+offset]),np.r_[sw,S['rigid_mg']]))
    R=rotation(d)
    batI=500*np.diag([(75+2.5**2)/12,12.5,(75+2.5**2)/12])
    ref+=R@batI@R.T+802*np.diag(np.sum(DIM**2)-DIM**2)/12
    theta=np.deg2rad(d['angles'])
    M=np.c_[np.cos(theta),np.sin(theta)]*S['M_A_m']
    phases=gauss[:,:,:5].sum((0,1))*h.prod()/8
    np.testing.assert_allclose(phases,np.r_[10400,goal,VQ],atol=.001)
    assert abs(mass.sum()-17682.8)<.01 and abs(cm-center).max()<.2
    rel=np.linalg.norm(I-ref)/np.linalg.norm(ref)
    assert rel<.05
    meta=dict(angles_deg=d['angles'],M_A_m=M,id=name,key=r['key'],mesh=filehash(FIXED),model=S['model'],vertices=len(node),hexes=len(conn),stable=int(mask.sum()),
              tail_fraction=weight[mask].sum()/mass.sum(),omitted_mm3=lost.sum()*h.prod(),max_omitted=lost.max(),
              shifts_mm=[hs,*q,bh,ch],phases=phases,mg=mass.sum(),phase_mg=phases*rho,cm=cm,independent_cm=center,inertia=I,reference_inertia=ref,
              relative_inertia=rel,axis=R[:,1],moment=phases[1:3,None]*M*1e-9,table=sha(tb),initial_gap=r['geometry']['lower'][1]+offset[1])
    dest=OUT/'imports'/(name+'.json')
    if dest.exists():
        saved=read(dest)
        for k in ['table','key','mesh']:assert saved[k]==meta[k]
    else:put(dest,meta)
    pack(LOC/(name+'_mesh.npz'),x=node,e=conn,ids=ids,tb=tb,rho=rho,M=M,mass=mass,axis=R[:,1],gauss=gauss)
    log('mapped',name,len(node),len(conn),mask.sum(),phases,rel)
    return meta
def mesh(name):
    FIXED=lattice(name)
    path=LOC/(name+'_mesh.npz')
    if not path.exists():build(name)
    g=load(path);r=read(OUT/'imports'/(name+'.json'))
    assert r['mesh']==filehash(FIXED) and sha(g['tb'])==r['table']
    assert np.array_equal(g['M'],r['M_A_m']) and r['key']==read(OUT/'design'/(name+'.json'))['key']
    return g
def transfer(g,p):
    a=(p-LO)/h
    base=np.floor(a).astype(int)
    loc=np.full(int(np.prod(NGRID+1)),-1)
    loc[g['ids']]=np.arange(len(g['ids']))
    idx=loc[np.ravel_multi_index((base[:,None]+gc).transpose(2,0,1),NGRID+1)]
    w=np.where(gc[None],(a-base)[:,None],1-(a-base)[:,None]).prod(2)
    assert not np.any((idx<0)&(w>1.e-8))
    return csr_matrix((w.ravel(),idx.clip(0).ravel(),np.arange(len(p)+1)*8),shape=(len(p),len(g['ids'])))
