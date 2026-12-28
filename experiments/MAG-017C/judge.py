"""Independent Q1 kinematics and measured admissibility. No screening solver imports."""
from native import *
AUD=OUT/'checks'
def fit(reference,frames):
    # Best Euclidean motion of reference markers at every frame, equal weights.
    p=reference-reference.mean(0)
    q=frames-frames.mean(1,keepdims=True)
    l,_,r=np.linalg.svd(q.transpose(0,2,1)@p)
    l[:,:,2]*=np.linalg.det(l@r)[:,None]
    R=l@r
    u=np.linalg.norm(q-p@R.transpose(0,2,1),axis=2)
    return R,np.sqrt(np.mean(u*u,axis=1)),np.max(u,axis=1)
def determinant(g,u):
    rows=[];dense=g['gauss'][:,:,:5].sum(2)>=P['hard']['dense']
    for i,du in enumerate(u):
        F=np.einsum('eis,qit->eqst',(g['x']+du)[g['e']],B,optimize=True)
        j=np.linalg.det(F);a,q=np.unravel_index(j.argmin(),j.shape)
        rows.append([j.min(),j.max(),j[dense].min(),j[dense].max(),a,q])
    return np.array(rows)
def phase_gap(u,m,R,lag):
    # Same physical material points. Remove only CM translation, retain rotations and deformation.
    a=u[160+lag:]-u[160:-lag]
    w=m/m.sum()
    a-=np.einsum('tij,i->tj',a,w)[:,None,:]
    rms=np.sqrt(np.einsum('tij,tij,i->t',a,a,w))
    pcb=R[160+lag:]@R[160:-lag].transpose(0,2,1)
    angle=np.rad2deg(np.arccos(((np.trace(pcb,axis1=1,axis2=2)-1)/2).clip(-1,1)))
    return dict(pairs=len(a),rms_mm=np.sqrt(np.mean(rms[:-1]**2)),peak_mm=max(rms),pcb_deg=angle[:-1].mean(),
                peak_pcb_deg=angle.max(),at_zero_mm=rms[::40],at_zero_pcb_deg=angle[::40]),rms,angle

def analyze(rec):
    label=rec['label'];name=rec['name'];out=AUD/(label+'.json')
    assert rec['state']=='solved' and rec['trace']['uniform'] and rec['end'] in (.24,.96)
    g=mesh(name);d,a,design=restore(name)
    imp=read(OUT/'imports'/(name+'.json'))
    raw=load(LOC/label/'native.npz')
    t=raw['data'];u=raw['nm']*1e-6
    x=g['x'];m=g['mass']
    n=len(t);full=abs(rec['end']-.96)<1.e-10
    assert n==(321 if full else round(rec['end']/.003)+1)
    cm=t[:,2:5]*1000/t[:,1,None]
    true_cm=np.einsum('tij,i->tj',x+u,m/m.sum(),optimize=True)
    mass_error=abs(t[:,1]*1.e6-imp['mg']).max()
    moment_error=abs(t[0,5:7]-np.sum(imp['moment'],axis=0)).max()
    cmerr=abs(cm-true_cm).max()
    ratio=t[:,7]/(t[:,1]*9.81)
    dil=abs(t[:,12:14]*1.e9/VQ-1)
    J=determinant(g,u)
    devices=[];rot=[];errors=[];peaks=[]
    def mapped(p):
        return p+offset+(transfer(g,p)@u.transpose(1,0,2).reshape(len(x),-1)).reshape(len(p),n,3).transpose(1,0,2)
    for s in surfaces(d):
        p=s[::13];w=mapped(p)
        R,err,peak=fit(p,w)
        devices.append(w.mean(1));rot.append(R);errors.append(err);peaks.append(peak)
    # Body-relative attitude from the initially horizontal PCB, never battery mounting tilt.
    A=rot[1]
    roll=np.unwrap(np.arctan2(A[:,2,1],A[:,1,1]))
    surf=edge(a[0])
    # All exterior crossings for the lowest y, subsample for distant point pair warnings.
    floor=np.full(n,np.inf)
    for chunk in np.array_split(surf,16):floor=np.minimum(floor,mapped(chunk)[:,:,1].min(1))
    p=surf[np.unique(np.floor(surf+.5).astype(int),axis=0,return_index=True)[1]]
    frames=mapped(p);hits=[]
    for j,q in enumerate(frames):
        pairs=cKDTree(q).query_pairs(.52,output_type='ndarray')
        if len(pairs) and np.any(np.linalg.norm(p[pairs[:,0]]-p[pairs[:,1]],axis=1)>3.):hits.append(j)
    del frames
    hard=P['hard']
    rigid_rms=np.max(errors,axis=1);rigid_max=np.max(peaks,axis=1)
    tests=dict(completed=rec['trace']['consecutive'] and rec['trace']['last'][1]>=rec['end']*1000-1e-4,
        at_rest=np.max(abs(u[0]))==0 and abs(roll[0])<1e-9 and floor[0]>0,
        mass=mass_error<.01,magnetization=moment_error<1e-7,centroid=cmerr<.000001,contact=ratio.max()>1,
        geometry=design['geometry']['ok'],noninverted=J[:,0].min()>0,
        material=J[:,2].min()>hard['sampled_J'][0] and J[:,3].max()<hard['sampled_J'][1],
        device_volume=dil.max()<hard['volume_drift'],device_shape=max(rigid_rms)<hard['shape_rms_mm'] and max(rigid_max)<hard['shape_peak_mm'])
    if not full:tests['impact_margin']=J[:,0].min()>.15 and J[:,1].max()<4
    valid=all(tests.values())
    r=dict(label=label,name=name,source='COMSOL',model=P['model'],key=rec['key'],code=rec['code'],settings=rec['settings'],frames=n,through_ms=t[-1,0]*1000,
        mass_error_mg=mass_error,cm_error_mm=cmerr,moment_error=moment_error,J_min=J[:,0].min(),J_max=J[:,1].max(),min_material=J[:,2].min(),max_material=J[:,3].max(),
        min_at_ms=3*J[:,0].argmin(),cell_min=int(J[J[:,0].argmin(),4]),peak_support=ratio.max(),first_peak_ms=3*ratio[:31].argmax(),dilation=dil.max(0),
        rms_shape=rigid_rms,peak_shape=rigid_max,roll_deg=abs(roll).max()*180/np.pi,minimum_shell_y=floor.min(),self_hits=hits,valid=valid)
    phase_data={}
    if full:
        z=cm[80:,2]-cm[80,2];q=ratio[160:-1]
        scored=ratio[80:-1]
        cycle=np.diff(cm[80::40],axis=0);dx6=cycle[:,0];dz=cycle[:,2]
        dx=dx6[2:];total=cm[-1,0]-cm[80,0]
        np.testing.assert_allclose(dx6.sum(),total,atol=1.e-11,rtol=0)
        v=np.where(scored>.01,t[80:-1,14]/np.maximum(t[80:-1,7],1e-12),0.)
        slip=3*v.reshape(6,40).sum(1)
        fast=(abs(dz)>.35)&(slip>.50)
        slide=bool(np.any(fast[1:]&fast[:-1]&(dz[1:]*dz[:-1]>0)))
        late=dx[2:].mean();early=dx[:2].mean()
        slow=(late<.75*early and early-late>.08) or (dx[-1]<dx[-2]<dx[-3] and dx[-1]<.70*dx.max() and dx.max()-dx[-1]>.08)
        airborne=ratio[80:]<=1e-8
        vals=[total/6,np.mean(roll[80:]**2),np.mean(z*z),np.mean(np.maximum(.1-scored,0)**2)]
        support=1+(t[-1,15]/t[-1,1]-t[160,15]/t[160,1])/(9.81*.48)
        quarters=np.diff(cm[80::10,0]).reshape(6,4)
        gaps={}
        for lag in [1,2]:
            key=str(lag)+'T'
            gaps[key],phase_data['rms_'+key],phase_data['pcb_'+key]=phase_gap(u,m,A,40*lag)
        r.update(quarters_mm=quarters,phase_gaps=gaps,balanced_support=support,
                 sampled_support_by_cycle=q.reshape(4,40).mean(1),
                 flight_resolution='3 ms only. Shorter gaps and continuous duration unknown.',
                 early_mm=early,late_mm=late,S6=total,D6=total/6,Dlast2=(cm[-1,0]-cm[240,0])/2,scored_frames=len(z),startup=dict(peak_roll_deg=np.degrees(abs(roll[80:161]).max()),peak_side_mm=abs(z[:81]).max(),slip_mm=slip[:2],unloaded=airborne[:81].sum()),
                 positive_J_017A=J[:,0].min()>.15 and J[:,1].max()<4)
        np.testing.assert_allclose(quarters.sum(1),dx6,atol=1e-10)
        tests.update(mean_support=.8<q.mean()<1.2 and .8<support<1.2,upright=np.min(A[:,1,1])>0,tilt=r['roll_deg']<=hard['roll_deg'],
            side=max(abs(z).max(),abs(cm[160:,2]-cm[160,2]).max())<=hard['side_mm'] and not slide,flight=not np.any(airborne[1:]&airborne[:-1]),
            self_contact=not hits,penetration=floor.min()>-hard['max_penetration_mm'],steady=not slow,net=np.all(dx>0))
        r.update(values=vals,mean_support=q.mean(),cycles=dx6,drift=dz,net_side=z[-1],peak_side=max(abs(z).max(),abs(cm[160:,2]-cm[160,2]).max()),
            backtrack=np.maximum(-np.diff(cm[80:,0]),0).reshape(6,40).sum(1),slip=slip,persistent=slide,unloaded=airborne.sum(),
            weak_frames=(scored<.1).sum(),per_cycle_roll=np.max(abs(roll[80:320].reshape(6,40)),axis=1)*180/np.pi,
            per_cycle_weak=np.mean(np.maximum(.1-scored,0).reshape(6,40)**2,axis=1),
            inactive_switches=np.sum(np.diff((scored>.01).astype(int))!=0),
            phases=quarters.mean(0))
        r['valid']=bool(valid and tests['mean_support'])
    r.update(tests=tests,failed=[k for k,v in tests.items() if not v],ok=all(tests.values()),checked=now())
    # All kinematics are integer nm, enabling reproduction of J and rigid fits.
    pack(LOC/'tracks'/(label+'.npz'),**raw,ratio=ratio,cm=cm,floor=floor,roll=roll,J=J,rotation=np.stack(rot),device_centers=np.stack(devices),
         rms_shape=np.stack(errors),max_shape=np.stack(peaks),volume_change=dil)
    pack(OUT/'evidence'/(label+'.npz'),data=t,ratio=ratio,cm=cm,floor=floor,roll=roll,J=J,pcb=A,**phase_data)
    put(out,r);log('audit',label,r['ok'],r['failed'],r.get('values'),r['J_min'])
    return read(out)
