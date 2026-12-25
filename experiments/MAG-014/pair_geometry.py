"""Geometry-only preparation of a common COMSOL mesh with conservative subcell phases."""
from metric import *
from design import fields,model,path
from material import phase,housing,Grid
from itertools import product
PAIR=OUT/'comsol'
def weights(tag):
    z,f=fields(tag)
    m=Grid(z,S['mu']['ABS'],f)
    phi=np.stack([interp(v,iw=m.iw) for v in f],axis=1)
    w,_,_=phase(phi,m.box,m.port)
    h=m.h
    rel=(m.P[:m.np]-m.P[:m.np].min(0))/h
    order=np.lexsort((rel[:,2],rel[:,1],rel[:,0]))
    tile=w.reshape(len(m.cells),m.np,5)[:,order].reshape(-1,2,3,2,4,2,3,5)
    octants=tile.mean((2,4,6)).reshape(len(m.cells),8,5)
    np.testing.assert_allclose(octants.mean(1)*h.prod(),m.V,atol=1e-9)
    cell=np.array(list(product([0,1],repeat=3)))
    gi=(1+(2*cell-1)/np.sqrt(3))/2
    Xg=(m.nodes[m.cells[:,0],None]+gi[None]*h).reshape(-1,3)
    # Index positions of the two-point tensor quadrature in the reference box.
    grid_idx=np.floor((Xg-LO)/h*2+1e-10).astype(int)
    ids=np.ravel_multi_index(grid_idx.T,2*m.n)
    table=np.zeros((8*m.n.prod(),5));table[ids]=octants.reshape(-1,5)
    # Volume contact is integrated over 4 native Y slices per octant.
    yz=tile[:,:,:,:,:,:,:,:3].sum(-1).mean((2,6)).transpose(0,1,2,4,3).reshape(-1,4)
    depth=np.zeros((len(table),4));depth[ids]=yz
    np.testing.assert_allclose(depth.mean(1),table[:,:3].sum(1),atol=1e-12)
    occ=table[ids]
    dv=h.prod()/8
    ph=occ.sum(0)*dv
    rho=np.r_[m.rho[0],m.rho[1],m.rho[1],m.mb/ph[3:]]
    mass=occ@rho*dv
    x0=Xg+m.offset
    cm=mass@x0/mass.sum()
    x=x0-cm;Q=x.T@(x*mass[:,None]);I=np.trace(Q)*np.eye(3)-Q
    # Control case uses lumped background masses plus exact rigid inertias.
    center=(m.mass@m.x0+m.mb@m.R0[:,0])/m.total
    u=m.x0-center;v=m.R0[:,0]-center
    J=u.T@(u*m.mass[:,None])+v.T@(v*m.mb[:,None]);J=np.trace(J)*np.eye(3)-J+np.diag(m.Is.sum(0))
    a=np.deg2rad(z['angles'][:2]);M=np.c_[np.cos(a),np.sin(a)]*S['M_A_m']
    moment=ph[1:3,None]*M*1e-9
    gap=min(edge(f[0])[:,1])+m.offset[1]
    g=read(path(tag))['geometry']
    info=dict(tag=tag,active=len(m.cells),vertices=len(m.nodes),exact_mm3=[g['gel'],*g['cores']],gauss_mm3=ph,mg=mass.sum(),reference_mg=m.total,
        center=cm,reference_center=center,inertia=I,reference_inertia=J,relative_inertia_error=np.linalg.norm(I-J)/np.linalg.norm(J),initial_gap=gap,
        angles=z['angles'][:2],device_volumes=ph[3:],fixed_Q=z['Q'],moment_Am2=moment,
        shell_hash=sha(f[0]),table_hash=sha(table),keys=sha(m.index))
    np.testing.assert_allclose(mass.sum(),m.total,rtol=2e-10)
    # Q1 hex order in COMSOL has reference X varying fastest.
    return m.x0/1000,m.cells[:,[0,4,2,6,1,5,3,7]],np.column_stack([table,depth]),rho,M,info
def save_input(t):
    x,e,tb,rho,M,info=weights(t)
    pack(LOC/(t+'_gauss.npz'),x=x,e=e,tb=tb,rho=rho,M=M)
    put(PAIR/(t+'_mesh.json'),info)
    return info
def reconstruct(t,n):
    # Signed distance samples on regular reference lattice; no level or gradient fitting.
    z,f=fields(t)
    axes=[np.linspace(lo,hi,int(k)+1) for lo,hi,k in zip(LO,HI,n)]
    pts=grid(axes)
    iw=simplex(np.ascontiguousarray(pts))
    loc=np.array(np.meshgrid(*[(x-x[0])/(x[-1]-x[0])*k for k,x in zip(n,AX)],indexing='ij'))
    return [nd.map_coordinates(interp(a,iw=iw).reshape(tuple(np.array(n)+1)),loc,order=1,mode='nearest',prefilter=False) for a in f]
def check():
    a,b=fields(SRC)[1],fields(A)[1]
    rms,stats=sizes(a,b)
    aa,bb=[save_input(k) for k in (SRC,A)]
    assert aa['keys']==bb['keys']
    u,v=[load(LOC/(k+'_gauss.npz')) for k in (SRC,A)]
    assert np.array_equal(u['e'],v['e']) and np.array_equal(u['x'],v['x'])
    # Coarse geometric level-set import tested against the native analytical tetrahedral map.
    x,y=[reconstruct(t,np.array(S['nominal'])) for t in (SRC,A)]
    ref=[];low=[]
    for f,g,raw,adj in zip(a,b,x,y):
        p,w=area_samples(f);q,j=area_samples(g)
        true=np.r_[surface_displacement(f,g,p),-surface_displacement(g,f,q)]
        pos=np.concatenate((p,q))
        nrm=np.maximum(.25,np.sqrt(sum(interp(d,pos)**2 for d in deriv(f))))
        approx=interp(adj-raw,pos)/nrm
        W=np.r_[w,j]
        ref.append(dict(rms=np.sqrt(W@(true**2)/W.sum()),peak=max(abs(true)),signed_mean=W@true/W.sum()))
        low.append(dict(transfer_rms=np.sqrt(W@(approx**2)/W.sum()),residual_rms=np.sqrt(W@((approx-true)**2)/W.sum()),peak=max(abs(approx))))
    # Revised import: evaluate original 0.5 mm six-tetra fields directly; round trip via actual SI payload.
    from io import BytesIO
    converted=[]
    for tag,arr in ((SRC,a),(A,b)):
        f=BytesIO();np.save(f,np.stack(arr)/1000);f.seek(0)
        recovered=list(np.load(f)*1000)
        converted.append(recovered)
        assert max(np.max(abs(i-j)) for i,j in zip(arr,recovered))<1.e-12
    plus=sizes(*converted)
    np.testing.assert_allclose(plus[0],rms,rtol=1e-9)
    # Compressed integration contrasts against unsubdivided subcell fields.
    delta=v['tb'][:,:5]-u['tb'][:,:5]
    dv=np.prod((HI-LO)/np.array(S['nominal']))/8
    signed=delta.sum(0)*dv
    diff=np.subtract(bb['gauss_mm3'],aa['gauss_mm3'])
    np.testing.assert_allclose(signed,diff,atol=1e-8)
    assert np.linalg.norm(delta)>0
    out=dict(created=now(),rms=rms,surfaces=stats,signed_pairs=ref,coarse_attempt=low,import_method='native tetrahedral phases to 6x8x6 samples, conservative 2x2x2 volume averages and four Y slices each',
        field_roundtrip_rms=plus[0],phase_change_mm3=signed,phase_L1_mm3=abs(delta).sum(0)*dv,
        centroid_delta=np.subtract(bb['center'],aa['center']),gap_delta=bb['initial_gap']-aa['initial_gap'],same_connectivity=True,
        limits='field roundtrip before averaging only; common FE solves on the subcell moments, no claim that hard microgeometry remains explicitly meshed')
    put(PAIR/'geometry.json',out);print('geometry',rms,'coarse',low,'mass',[aa['mg'],bb['mg']],'inertia',[aa['relative_inertia_error'],bb['relative_inertia_error']],'delta',signed)
if __name__=='__main__':check()
