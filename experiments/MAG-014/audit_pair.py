"""Independent kinematics check using only the released displacement and material fields."""
from jacobian14 import *
ROOT_A=QDIR.parent
CASES=('3163_019','3163_019_A')
def shape_audit():
    rows=[]
    for case in ['reference019','hg019','mx019','mx019A']:
        t=read(QDIR/(case+'.json'))['tag']
        a=load(QDIR/(case+'.npz'))
        x,e,N,B,pos,tb,w=lattice(t)
        r=read(QDIR/'model.json')
        cell=r['id'];nodes=e[cell];node=r['node']
        c=x[nodes];v=c-c.mean(0);v/=abs(v).max(0)
        # Project out the affine least-squares fit. Q1 vertex positions in mm.
        A=np.c_[np.ones(8),v]
        P=np.eye(8)-A@np.linalg.pinv(A)
        for j,q in enumerate(a['nm']):
            disp=q[nodes]*1.e-6
            J=np.linalg.det(np.einsum('is,qit->qst',c+disp,B))
            rows.append(dict(case=case,time_ms=round(1000*a['data'][j,0],6),cell=cell,lowest_J=J.min(),index=J.argmin(),
               nonaffine_rms_mm=np.linalg.norm(P@disp)/np.sqrt(8),node=node,displacement_mm=(q[node]*1.e-6).tolist(),
               support=a['ratio'][j],center_mm=a['cm'][j].tolist()))
    return rows
def validate_native(t,native):
    a=load(LOC/(t+'_gauss.npz'))
    x,e,N,B,pos,tb,w=lattice(t)
    p=read(ROOT_A/(t+'_mesh.json'))
    assert len(e)==961 and len(x)==1370
    # Eight-point quadrature. Integrate rho times trilinear shape functions;
    # accumulate at the vertices and normalize for the whole body.
    wt=tb[:,:,:5]@a['rho']
    dv=np.prod((HI-LO)/np.array(S['nominal']))/8
    node_mass=np.bincount(e.ravel(),weights=(wt@N*dv).ravel())
    np.testing.assert_allclose(node_mass.sum(),p['reference_mg'],atol=1.e-8,rtol=1.e-11)
    np.testing.assert_allclose(node_mass@x/node_mass.sum(),p['center'],atol=1.e-8)
    ref=load(QDIR/('mx019.npz' if t==CASES[0] else 'mx019A.npz'))
    if native is None:src=ref
    else:
        src=load(ROOT_A/(native+'.npz'))
        np.testing.assert_allclose(src['x0'],x,atol=1.e-10)
        np.testing.assert_array_equal(src['e'],e)
    dx=src['u']*.001 if 'u' in src else src['nm']*1.e-6
    cm=np.einsum('tij,i->tj',dx+x,node_mass/node_mass.sum(),optimize=True)
    err=abs(cm-src['cm'])
    precision=.00050001 if 'u' in src else .00000051
    if err.max()>precision:raise AssertionError(('CM from all vertices',float(err.max())))
    z=dict(id=t,verified_frames=len(cm),mg=node_mass.sum(),max_vertex_cm_error_mm=err.max(),
           short_peak_ratio=ref['ratio'].max(),prefix_cm_error_mm=np.linalg.norm(src['cm'][:31]-ref['cm'],axis=1).max())
    if native is None:return z
    # Separate computation of the score and window, not the solver's own outputs.
    assert cm.shape==(321,3)
    np.testing.assert_allclose(src['data'][:,0],np.arange(321)*.003,atol=1.e-10)
    D=(cm[-1,0]-cm[160,0])/4
    res=read(ROOT_A/(native+'.json'))
    if abs(D-res['D'])>.00025001:raise AssertionError('D outside rounding envelope')
    support=src['data'][:,7]/(9.81*src['data'][:,1])
    np.testing.assert_allclose(support,src['ratio'],atol=1.e-10)
    np.testing.assert_allclose(res['support'],support[160:320].mean(),atol=1.e-10)
    direct_cycle=np.diff(src['cm'][160::40,0])
    np.testing.assert_allclose(direct_cycle,res['cycles'],atol=1.e-12)
    assert np.all(np.isfinite(src['data']))
    z.update(D_from_nodes=D,D_solver=res['D'],absolute_error=abs(D-res['D']),mean_support=res['support'],
             J_min=res['checks']['min_J'],J_max=res['checks']['max_J'],passed=res['valid'])
    return z
def ready():
    for t in CASES:
        f=LOC/(t+'_gauss.npz')
        if not f.exists():
            from pair_geometry import weights
            x,e,tb,rho,M,info=weights(t)
            assert info['table_hash']==read(ROOT_A/(t+'_mesh.json'))['table_hash']
            pack(f,x=x,e=e,tb=tb,rho=rho,M=M)
def check():
    ready()
    result=[]
    for t in CASES:
        name='recheck_'+t
        r=read(ROOT_A/(name+'.json')) if (ROOT_A/(name+'.json')).exists() else {}
        result.append(validate_native(t,name if r.get('state')=='done' else None))
    return result
if __name__=='__main__':print(json.dumps(check(),ensure_ascii=False,default=native,indent=2))
