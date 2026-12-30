"""H0 large joint update. Phase data suggest one design ray, never a scored sensitivity."""
from basis_e import *
from design_e import compare_fields
from metrics_e import unpack,metrics
from model_e import get_table
ROOT='H0'
def estimate():
    path=L/'modes/H0_joint.npz';out=S/'directions/H0_joint.json'
    if path.exists() and out.exists():
        raw=m.load(path)['raw'];data=load_json(out)
        assert [m.sha(e) for e in raw]==data['hashes']
        return raw,data
    g,t,mag,u=unpack(ROOT,True)
    w=g['gauss'].reshape(-1,10)
    N,Dx,h=basis();e=g['e']
    init=(N@g['x'][e]).reshape(-1,3)
    cells=np.floor((init-[-1,.2,-13])/h*2).astype(int)
    idx=np.ravel_multi_index(cells.T,(64,12,16))
    np.testing.assert_array_equal(g['tb'][idx],w)
    z=np.zeros((len(g['tb']),9));inner=np.zeros((len(w),2));outer=np.zeros((len(w),4))
    dz=(.2+(cells[:,1,None]+(np.arange(4)+.5)/4)*20/12)-init[:,1,None]
    mag0=np.pad(g['M'],((0,0),(0,1)))
    dm=np.column_stack([-mag0[:,1],mag0[:,0],np.zeros(2)])
    vol=h.prod()/8*1.e-9
    assert np.max(abs(t[300:,7]))>0 and min(t[300:,7])>0
    refs=range(300,1200,3)
    angle=[];density=[];err=[]
    for j in refs:
        # The third quarter is the repeated two-end backward motion. Also
        # retain all other phases to avoid optimizing a single snapshot.
        weight=1.+float(75<=j%150<112)
        points=(N@(g['x']+u[j])[e]).reshape(-1,3)
        B,G=field(points/1000,drive(j*.001))
        F=np.einsum('eia,qib->eqab',(g['x']+u[j])[e],Dx).reshape(-1,3,3)
        normal=t[j,7];fx=mag[j,1]+mag[j,4]
        dFx=np.zeros(2);f=0.
        for k in range(2):
            unit=F@mag0[k];turn=F@dm[k]
            b=np.einsum('nij,ni->nj',G,unit)
            da=np.einsum('nij,ni->nj',G,turn)
            f+=vol*w[:,1+k]@b[:,0]
            # Frozen translation proxy for selecting an angular ray.
            # Fixed-trajectory magnetic work adds direct torque to shape cues.
            v=(3*u[j]-4*u[j-1]+u[j-2])/2
            mrate=np.einsum('eia,qib->eqab',v[e],Dx).reshape(-1,3,3)*1000
            direct=np.sum((mrate@mag0[k])*B,axis=1)
            inner[:,k]+=weight*vol*((b[:,0]+fx/normal*b[:,1])/normal+direct/normal/.02)
            dFx[k]=vol*(w[:,1+k]@(da[:,0]+fx/normal*da[:,1]))/normal
        angle.append(dFx);density.append(weight)
        vel=(N@v[e]).reshape(-1,3)
        pp=1.04e8*vol*np.maximum(0.,.36-points[:,1,None]-dz*F[:,1,1,None])**2
        pp*=1.-.65*vel[:,1,None]/np.hypot(.03,vel[:,1,None])
        n=np.sum(w[:,5:9]*pp,axis=1)
        speed=np.sqrt(vel[:,0]**2+vel[:,2]**2+.005**2)
        fr=-.52*vel[:,0]/speed
        # Pressure sensitivity to the four near-floor occupancy fractions.
        outer+=weight*pp*(fr[:,None]-fx/normal)/normal
        err.append([abs(n.sum()-normal),abs(n@fr-t[j,10]),abs(f-mag[j,1])])
    err=np.max(err,axis=0)
    assert max(err)<3.e-4,err
    ang=np.average(angle,axis=0,weights=density)
    z[idx,1:3]=inner/np.max(abs(inner))
    z2=z.copy();z2[:]=0;z2[idx,5:9]=outer/np.max(abs(outer))
    raw=np.stack([pullback(ROOT,z2)[0],*pullback(ROOT,z)[1:]])
    params=charts_from(ROOT,raw)
    ratios=[];rms=[]
    for c in params[-1]:
        ratio=np.max(abs(c.linear))/c.speed
        ratios.append(ratio)
        # Same box limit per material. Allow room for future expansion.
        rms.append(min(.03,.055/ratio))
    # Maximize the initial proxy along the tangent of each surface subject to
    # its box and the overall trust ball. Real response still requires COMSOL.
    s=np.array(rms)/.01
    v=np.r_[s,np.sqrt(90**2-s@s)*ang/np.linalg.norm(ang)]
    record=dict(seed=ROOT,source='fixed-path force to support ratio, contact, magnetic work',
        scored_gradient=False,frames=len(refs),risk_phase_ms=[75,112],phase_weight=2.,
        angular_cue=ang,angular_full_phase=np.mean(angle,axis=0),max_force_residual_N=err,
        peak_to_rms=ratios,linear_rms_mm=rms,unit_norm=90.,initial_x=v,hashes=[m.sha(x) for x in raw])
    m.pack(path,raw=raw);dump(out,record,True)
    return raw,record
def charts_from(name,raw):
    d,a,r=m.restore(name)
    return d,a,r,[Chart(i,f,raw[i]) for i,f in enumerate(a)]
def joint(name,scalar,radius):
    raw,r=estimate();params=charts_from(name,raw)
    x=np.array(r['initial_x'])*scalar
    # Reproject shape only if the static envelope binds. Physical angles
    # retain their original convention and never exceed the amended cap.
    attempts=[]
    for scale0 in [1.,.83,.7,.60,.50,.40,.32,.25,.17,.10]:
        z=x.copy();z[:3]*=scale0
        try:q=repaired(name,params,z,radius,angle_limit=36.)
        except ValueError as ex:
            attempts.append(dict(shape_scale=scale0,why=str(ex)[:250]));continue
        if q['scale']<.92 and scale0>.13:
            attempts.append(dict(shape_scale=scale0,log=q['log']));continue
        # Large steps warrant extra samples on lattice diagonals and at
        # triangle centroids, in both directions. Do not relax the local cap.
        from shape_e import surface
        def dense(f,b):
            xyz=np.vstack([m.edge(f,extra=True),surface(f).mean(1)])
            return float(max(abs(surface_displacement(f,b,xyz))))
        cap=[max(dense(f,u),dense(u,f)) for f,u in zip(params[1],q['fields'])]
        attempts.append(dict(shape_scale=scale0,dense_peak=cap,inside=bool(max(cap)<=.13)))
        if max(cap)>.13:continue
        q['log']=attempts+q['log']
        return q
    raise ValueError('no valid joint change')
if __name__=='__main__':
    raw,r=estimate()
    print('direction',r)
    for a in [.5,1.,1.5,2.,-1.]:
        q=joint(ROOT,a,90*abs(a))
        print('static only',a,'r',q['r'],'x',q['x'],'max',max(v['peak'] for v in q['parts']),
              'gap',q['geo']['min_gap'],'steps',len(q['log']),flush=True)
