"""All diagnostics use the forward states. No additional dynamics."""
from bind17 import *
from measure import reactions
def grade(cm,R,stats,load,slip,rules):
    roll=np.rad2deg(np.unwrap(np.arctan2(R[:,1,5,1],R[:,1,4,1])))
    dx,dy,dz=np.diff(cm[160::40],axis=0).T
    q=load[160:320];z=cm[160:,2]-cm[160,2]
    ratio=stats[161:,5].sum()/(480*G0) # stats[:,5] here is impulse divided by total mass
    air=q<=1.e-8;flight=stats[161:,8].max()
    gl=3*slip[160:320].reshape(4,40).sum(1)
    fast=(abs(dz)>rules['slide_z_mm'])&(gl>rules['slide_v_integral_mm'])
    sustained=bool(np.any(fast[1:]&fast[:-1]&(dz[1:]*dz[:-1]>0)))
    early=dx[:2].mean();late=dx[2:].mean()
    slow=(late<.75*early and early-late>.08) or (dx[-1]<dx[-2]<dx[-3] and dx[-1]<.70*dx.max() and dx.max()-dx[-1]>.08)
    peak=abs(roll).max();side=abs(z).max()
    tests=dict(advance=np.all(dx>0),steady=not slow,upright=R[:,1,4,1].min()>0,
        roll=peak<=rules['roll_deg'],side=side<=rules['peak_z_mm'],slide=not sustained,
        support=.8<ratio<1.2,flight=not np.any(air[1:]&air[:-1]) and flight<6-1.e-8)
    D=(cm[-1,0]-cm[160,0])/4
    return dict(status='pass' if all(tests.values()) else 'physical',failed=[k for k,v in tests.items() if not v],
        D=D,cycles=dx,roll_deg=peak,late_roll_deg=abs(roll[160:]).max(),peak_Z_mm=side,net_Z_mm=z[-1],dz=dz,
        slip_mm=gl,sustained=sustained,support=ratio,sampled_support=q.mean(),peak_support=q.max(),
        weak_samples=int((q<.1).sum()),air_samples=int(air.sum()),longest_air_ms=flight,
        min_J=stats[:,0].min(),max_J=stats[:,1].max(),max_bond_mm=stats[:,3:5].max(0),
        backtrack_mm=np.maximum(0,-np.diff(cm[160:,0])).sum()/4,
        phases_mm=np.diff(cm[160::10,0]).reshape(4,4).mean(0),
        cycle_support=stats[161:,5].reshape(4,40).sum(1)/(120*G0))
def measure_result(m,y,track,check):
    cm,x,v,R=y['cm'],y['x'],y['v'],y['R']
    st=y['stats'].copy();st[:,5]/=m.total
    assert len(cm)==321 and all(np.isfinite(u).all() for u in (cm,x,v,R,st))
    assert np.max(abs(v[0]))==0 and np.array_equal(x[0],m.x0) and np.array_equal(R[0],m.R0)
    # Independent CM and vertical momentum balance over scored intervals, including both inserts.
    alt=(m.mass@x+(m.mb@R[:,:,0,:]))/m.total
    np.testing.assert_allclose(alt,cm,atol=1.e-9,rtol=0)
    vy=(v[:,:,1]@m.mass+R[:,:,1,1]@m.mb)/m.total
    balance=np.max(abs(np.diff(vy[160:])+3*G0-st[161:,5]))
    assert balance<1.e-8 and st[:,0].min()>.15 and st[:,1].max()<4.
    load=np.zeros(321);slip=np.zeros(321);cop=np.zeros((321,2));low=np.zeros(321)
    bins=np.zeros(len(m.P),dtype=np.int64);A=arrays(m)
    for i in range(321):
        if i%40==0:check()
        n,p,_,s=reactions(x[i],v[i],R[i],A,i*STRIDE,bins,bins,bins)
        load[i]=n.sum()/(m.total*G0)
        if load[i]>.01:
            slip[i]=s[:,:,3].sum()/p.sum()
            cop[i]=(n@x[i])[[0,2]]/n.sum()
            low[i]=n[m.nodes[:,0]<cm[0,0]].sum()/n.sum()
    row=grade(cm,R,st,load,slip,read(ROOT/'rules.json'))
    row.update(momentum_error_mm_ms=balance,cm_error_mm=abs(alt-cm).max(),
               low_share=np.average(low[160:320],weights=load[160:320]) if load[160:320].sum()>0 else None)
    # Store 1 nm nodal displacements for playback. Exact CM, insert motion and loads stay double.
    assert np.max(abs(x-x[0]))<2100
    displacement=np.rint((x-x[0])*1e6).astype('i4')
    pack(track,nm=displacement,x0=x[0],ids=m.ids,cm=cm,R=R,stats=st,load=load,slip=slip,
         cop=cop,low=low,vy=vy,mass=m.mass,mb=m.mb,mu=m.mu)
    return row
