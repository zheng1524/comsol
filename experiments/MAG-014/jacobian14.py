"""Independent Q1 deformation-gradient reconstruction at the 2x2x2 Gauss points."""
from common import *
QDIR=OUT/'comsol'/'landing'
def lattice(tag):
    a=load(LOC/(tag+'_gauss.npz'));x=a['x']*1000;e=a['e'];h=(HI-LO)/np.array(S['nominal'])
    corner=np.rint((x[e[0]]-x[e[0,0]])/h).astype(int)
    np.testing.assert_allclose(x[e],x[e[:,0],None]+corner*h,atol=1e-10)
    gp=(1+(2*corner-1)/np.sqrt(3))/2
    wt=np.where(corner[None],gp[:,None,:],1-gp[:,None,:])
    N=wt.prod(2);B=N[:,:,None]/wt*(2*corner[None]-1)/h
    node=x[e];pos=np.einsum('qi,eit->eqt',N,node)
    idx=np.floor((pos-[-1,.2,-13])/h*2).astype(int)
    tb=a['tb'][np.ravel_multi_index(idx.transpose(2,0,1),(64,12,16))]
    w=tb[:,:,:5].sum(2)
    return x,e,N,B,pos,tb,w
def series(name):
    info=read(QDIR/(name+'.json'));q=load(LOC/name/'q.npz')
    x,e,N,B,pos,tb,w=lattice(info['tag']);rows=[]
    for j,du in enumerate(q['nm']):
        F=np.einsum('eis,qit->eqst',(x+du*1.e-6)[e],B,optimize=True)
        det=np.linalg.det(F)
        a,b=np.unravel_index(det.argmin(),det.shape)
        p,r=np.unravel_index(det.argmax(),det.shape)
        rows.append(dict(ms=1000*q['data'][j,0],support=q['ratio'][j],min_J=det.min(),max_J=det.max(),e=a,gp=b,xyz=pos[a,b],w=w[a,b],avg=w[a].mean(),
                         e_max=p,xyz_max=pos[p,r],w_max=w[p,r],avg_max=w[p].mean(),
                         min_dense_J=det[w>=.01].min(),max_dense_J=det[w>=.01].max()))
    return rows
if __name__=='__main__':
    for name in sys.argv[1:]:
        rows=series(name);put(QDIR/(name+'_jacobian.json'),rows)
        for r in rows[-7:]:print(name,' '.join(k+'='+str(np.round(v,6)) for k,v in r.items()))
