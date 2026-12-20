"""Parse COMSOL exports and audit the deformed Q2 field (mm, s, N)."""
from native import *
from mesh import verify,shape9,grid9
from geometry import reference,shape,vectors,RHO
import re
def parse(d):
    data=[]; uv=[]; tags=[]; step=[]; dof=[]
    with (d/'batch.log').open('rb') as reader:
        for raw in reader:
            if raw.startswith(b'V4 NODE '):
                _,_,index,row=raw.split(b' ',3)
                if int(index)!=len(uv): raise ValueError('frame order')
                uv.append(np.fromstring(row,sep=' ',dtype=np.float32).reshape(4,-1).T)
            elif raw.startswith(b'V4 DATA '):
                data.append(np.fromstring(raw[8:],sep=' '))
            elif raw.startswith(b'V4 '):
                tags.append(raw.decode('gb18030','replace').strip())
            elif re.match(rb'^\s+\d+\s+[0-9.eE+-]+\s+[0-9.eE+-]+\s+',raw):
                a=raw.split()
                try: step.append([int(a[0]),float(a[1]),float(a[2])])
                except ValueError: pass
            elif b'\xd7\xd4\xd3\xc9\xb6\xc8' in raw or b'degrees of freedom' in raw:
                dof.append(raw.decode('gb18030','replace').strip())
    return np.asarray(data),np.asarray(uv),tags,np.asarray(step),dof
def check_material(d,a,strip):
    pieces=a[11:11+5*(3+d['k'])].reshape(-1,5)
    vol=pieces[:,0]*1e9
    cm=pieces[:,1:3]*1e12/np.where(vol[:,None]>0,vol[:,None],1.)
    mag=pieces[3:,3:]
    verify_result=verify(d,vol,cm,mag,strip)
    e=np.array([42700,12e6,12e6]+[163000]*d['k'])
    nu=np.array([.49,.3,.3]+[.49]*d['k'])
    expected=np.array([vol@(e/(2+2*nu)),vol@(e/(3-6*nu)),.8*(vol.sum()-sum(vol[1:3]))])*1e-9
    if not np.allclose(expected,a[8:11],rtol=2e-6,atol=1e-14) or abs(vol@RHO[:len(vol)]*1e-9/a[1]-1)>1e-6:
        raise ValueError('integrated constitutive mapping')
    return dict(**verify_result,volume=vol,centroids=cm,mag=mag,mg=a[1]*1e6,material=a[8:11])
def evaluate(folder,spec,slot):
    a,uv,tags,steps,dof=parse(folder)
    d=spec['design'];strip=spec['strip']
    meta=dict(evidence=tags,dof_output=dof,frames=len(a),internal_steps=len(steps))
    if len(steps)>0:meta.update(min_step=steps[:,2].min(),max_step=steps[:,2].max(),small_steps=(steps[:,2]<spec['dt']*.999).sum())
    if not any(s.startswith('V4 SOLVED') for s in tags):
        tail=(folder/'batch.log').read_bytes()[-1800:].decode('gb18030','replace')
        if '收敛' in tail or '步长' in tail or '重复误差' in tail or 'converg' in tail:
            status='solve_failed'
        elif '错误' in tail or 'Error' in tail or 'Exception' in tail:status='model_error'
        else: status='interrupted'
        return dict(state=status,message=tail[-760:],**meta)
    m=build(d,spec['fine'],strip)
    n=round(spec['end']/spec['output'])+1
    if len(a)!=n or uv.shape!=(n,len(m['nodes']),4) or not np.allclose(a[:,0],np.arange(n)*spec['output'],atol=1e-9):
        return dict(state='missing_frames',**meta)
    if not np.isfinite(uv).all() or not np.isfinite(a).all(): return dict(state='export_failed',message='nonfinite',**meta)
    t=a[:,0]; cm=a[:,2:4]/a[:,1,None]*1000
    path=OUT/'traces'/(folder.name+'.npz'); path.parent.mkdir(exist_ok=True)
    np.savez_compressed(path,t=t,cm=cm,integrals=a,field=uv,steps=steps,
        **{k:m[k] for k in ['points','nodes','cells','id','ids9','edges','nx','ny']})
    meta.update(trace=path.name,trace_sha=digest(path))
    meta['readback']=check_material(d,a[0],strip)
    _,w=integrate(d,m)
    ind=(m['nodes'].T@w+np.einsum('tnj,n->jt',uv[:,:,:2],w).T)/w.sum()
    meta['cm_error_mm']=np.max(np.linalg.norm(ind-cm,axis=1))
    if meta['cm_error_mm']>.0001: raise ValueError('independent mass tracking')
    if strip:
        initial=a[0,7]
        slope=np.polyfit(t[5:31],a[5:31,6],1)[0]
        err=max(abs(initial/5.9424e-7-1),abs(slope/5.9424e-7-1))
        return dict(state='ok' if err<=.01 else 'control_failed',torque=initial,slope=slope,error=err,**meta)
    return dynamics(a,uv,m,spec,slot,meta,cm,folder)

def strain(m,uv):
    z=m['nodes'][m['ids9']]
    idx=(m['id']==2)|(m['id']==3)
    # Tensor product corners, midsides, center and four Gauss points.
    gl=[.5-.5/np.sqrt(3),.5+.5/np.sqrt(3)]
    phi=np.stack([shape9(x,y)[1:] for pts in ([0.,.5,1.],gl) for x in pts for y in pts])
    D=np.linalg.inv(phi[:,None]@z)@phi[:,None]
    Jmin=1.; lam=1.; err=0.; dev=[]
    for t in range(0,len(uv),16):
        cur=uv[t:t+16,m['ids9'],:2]
        ft=D[None]@cur[:,None]+np.eye(2)
        a,b,c,d=ft.reshape(*ft.shape[:-2],4).transpose(3,0,1,2)
        J=a*d-b*c
        A=(a*a+b*b+c*c+d*d)/2
        high=np.sqrt(A+np.sqrt(np.maximum(0,A*A-J*J)))
        low=J/np.maximum(high,1e-12)
        # The outer silicone shares F even over the stiff footprint.
        Jmin=min(Jmin,J.min())
        lam=max(lam,high.max())
        err=max(err,abs(high[:,:,idx]-1).max(),abs(low[:,:,idx]-1).max())
        dev.append(abs(J-1).astype('f'))
    return dict(Jmin=Jmin,stretch=lam,module_strain=err,
                Jdev_q50_q95_q99_max=np.quantile(np.concatenate(dev),[.5,.95,.99,1.]))
def crossing(b):
    i,j=np.triu_indices(b.shape[1],2)
    # Ignore the two segments meeting at the wraparound corner.
    good=(j-i)<b.shape[1]-1
    i,j=i[good],j[good]
    def cross(u,v):return u[...,0]*v[...,1]-u[...,1]*v[...,0]
    for t in range(0,len(b),32):
        a=b[t:t+32];p=np.roll(a,-1,axis=1)-a
        lo=np.minimum(a,a+p);hi=np.maximum(a,a+p)
        h,l=np.where(((lo[:,i]<=hi[:,j])&(lo[:,j]<=hi[:,i])).all(axis=2))
        u,v=p[h,i[l]],p[h,j[l]]
        r=a[h,j[l]]-a[h,i[l]]
        if np.any((cross(u,r)*cross(u,r+v)<0)&(cross(v,-r)*cross(v,u-r)<0)):return True
    return False
def boundary(m,uv):
    nx,ny=m['nx'],m['ny']
    q=(uv[:,:,:2]+m['nodes']).reshape(len(uv),2*ny+1,2*nx+1,2)
    # Exact traces at quarter points on all Q2 exterior edges.
    edge=np.concatenate((q[:,0,:-1],q[:,:-1,-1],q[:,-1,:0:-1],q[:,:0:-1,0]),axis=1)
    start=edge[:,::2];mid=edge[:,1::2];end=np.roll(start,-1,axis=1)
    dense=np.stack([start,.375*start+.75*mid-.125*end,mid,-.125*start+.75*mid+.375*end],axis=2)
    rim=dense.reshape(len(q),-1,2)
    # First side sample excludes the shared corner. Test inward edge orientation too.
    sides=rim[:,4*nx+1:,1]
    unsupported=np.min(sides)<-1e-6
    bottom=rim[:,:4*nx+1]
    g=bottom[:,:,1]
    slope=np.diff(bottom,axis=1)[:,:,0]
    unsupported|=bool(np.any((slope<0)&(np.minimum(g[:,:-1],g[:,1:])<0)))
    midline=(q[:,0]+q[:,-1])/2
    seg=np.diff(midline,axis=1)
    angle=np.unwrap(np.arctan2(seg[:,:,1],seg[:,:,0]),axis=1)
    ds=np.linalg.norm(seg,axis=2)
    kappa=np.diff(angle,axis=1)/np.maximum(1e-8,(ds[:,1:]+ds[:,:-1])/2)
    peak=abs(kappa).argmax(axis=1)
    return dict(penetration=max(0,-np.min(g)),min_other_edge=sides.min(),unsupported=bool(unsupported),
                 crossing=crossing(rim)),dict(arch=np.ptp(midline[:,:,1],axis=1),
        curvature=kappa,peak_x=m['nodes'].reshape(2*ny+1,2*nx+1,2)[0,1:-1,0][peak],contact=g<=0,
        contact_x=bottom[:,:,0],tilt=np.arctan2(*(midline[:,-1]-midline[:,0]).T[::-1]))
def score(cm):
    steps=np.diff(cm[240::60,0]); dx=np.diff(cm[240:,0])
    s=(cm[-1,0]-cm[240,0])/4
    p=np.maximum(dx,0).sum()/4; back=-np.minimum(dx,0).sum()/4
    assert abs(s-p+back)<1e-10
    stable=bool(np.min(steps)>0 and s>.05 and np.ptp(steps)<=max(.08,.35*abs(s)))
    return dict(S_raw=s,cycles=steps,P=p,R=back,stable=stable,body_lengths=s/24)
def dynamics(a,uv,m,spec,slot,meta,cm,folder):
    t=a[:,0];mass=a[0,1]
    left,right,tx,powx,powy,slip,area=a[:,-7:].T
    fn=left+right; W=mass*9.81
    I=lambda u:np.trapezoid(u[240:],t[240:])
    rx=(I(tx)-(a[-1,4]-a[240,4]))/(W*.48)
    ry=(I(fn-W)-(a[-1,5]-a[240,5]))/(W*.48)
    limits=read(HOME/'config.json')['tolerance']
    valid=score(cm)
    ext,diag=boundary(m,uv); S=strain(m,uv)
    diagnostics=OUT/'traces'/(folder.name+'-diag.npz')
    np.savez_compressed(diagnostics,**diag)
    meta.update(**ext,**S,**valid,diag=diagnostics.name,diag_sha=digest(diagnostics),
                support=I(fn)/(W*.48),horizontal_range=np.ptp(cm[:,0]),impulse_error=[rx,ry],
                work=I(powx),work_total=np.trapezoid(powx,t),slip_mm=1000*I(slip)/(W*.48),
                min_support=fn.min(),max_slip_power=powx.max(),floor_area=area[0],flight_frames=sum(fn[240:]<1e-10))
    meta['per_cycle']=[]
    for i in range(240,480,60):
        ix=slice(i,i+61)
        meta['per_cycle'].append(dict(arch_mm=diag['arch'][ix].max(),
            left_Ns=np.trapezoid(left[ix],t[ix]),right_Ns=np.trapezoid(right[ix],t[ix]),
            slip_mm=1e3*np.trapezoid(slip[ix],t[ix])/(W*.12),peak_kappa=np.max(abs(diag['curvature'][ix]))))
    issues=[]
    for flag,failed in [
        ('penetration',ext['penetration']>limits['penetration_mm']),('J',S['Jmin']<=limits['J']),
        ('stretch',S['stretch']>limits['stretch']),('module',S['module_strain']>limits['strain_load']),
        ('impulse',max(abs(rx),abs(ry))>limits['impulse']),('support',min(fn)<-1e-12),
        ('work',max(meta['work'],meta['work_total'])>limits['positive_work_J'] or max(powx)>1e-10),
        ('side/top',ext['unsupported']),('self',ext['crossing'])]:
        if failed:issues.append(flag)
    if slot=='CTRL-P2':
        meta['drift']=max(abs(np.diff(cm[120::60,0])))
        if meta['drift']>=1e-4 or abs(meta['support']-1)>=.02:issues.append('P2')
    if slot=='CTRL-P3':
        mom=np.array(meta['readback']['mag'])
        meta['initial_Y_test_torques']=mom[:,0]*1e-4
        if meta['horizontal_range']>=1e-5 or max(abs(tx))>1e-12 or not np.allclose(mom[:,0],[.0029712,-.0029712],rtol=.005):
            issues.append('P3')
    state='unsupported_motion' if ext['unsupported'] or ext['crossing'] else 'physical_invalid' if issues else 'ok'
    if issues:meta['stable']=False
    return dict(**meta,state=state,S=meta['S_raw'] if not issues else None,message=','.join(issues))
