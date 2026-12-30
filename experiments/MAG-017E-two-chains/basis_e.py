"""Choose physically motivated, fixed-volume surface modes; no design derivatives inferred.
A frozen trajectory suggests directions only. D and every risk slope need new full solves.
"""
from paths_e import *
from metrics_e import metrics,unpack
from verify_points import basis
from sphere import drive,field
from scipy.special import softmax
sys.path.insert(0,str(WORK))
import mapping as m
from shape import Chart
from pullback import pullback
from surface import surface_displacement,area_samples
from material_change import difference
from build import geometry
from timing import rig_id

def remap(name,fields):
    return m.build(name,freeze=False,probe=fields)
def material_basis(name,goal='advance'):
    rec=metrics(name)
    assert rec['route']!='HOLD'
    g,t,mag,u=unpack(name,True)
    pose,a,r=m.restore(name)
    assert r['key']==rec['key'] and m.sha(g['tb'])==rec['sha_table']
    assert np.array_equal(g['tb'],m.mesh(name)['tb'])
    N,Dx,h=basis()
    nodes=g['e'];n=len(nodes);w=g['gauss'].reshape(-1,10)
    pr=(N@g['x'][nodes]).reshape(-1,3)
    cell=np.floor((pr-np.array([-1.,.2,-13.]))/h*2).astype(int)
    ix=np.ravel_multi_index(cell.T,(64,12,16))
    assert len(np.unique(ix))==len(ix) and np.array_equal(g['tb'][ix],w)
    dz=(.2+(cell[:,1,None]+(np.arange(4)+.5)/4)*20/12)-pr[:,1,None]
    Cm=t[:,2:5]/t[:,1,None]*1000.
    W=t[:,1]*9.81
    bwr=t[:,7]/W
    bt=np.loadtxt(S/'traces'/(name+'.csv'),delimiter=',',skiprows=1,usecols=(6,7))
    # Pressure reconstruction uses a strided subset only for selecting the coordinate system.
    # Sampling of every score and acceptance rule stays at 1 ms.
    ref={'tilt':rec['roll_at'],'upright':rec['roll_at'],'side_exc':rec['side_at'],'side_slide':rec['side_at'],
         'impact_peak':rec['peak_ms'],'impact_rise':rec['rise_end_ms'],'loaded_transfer':rec['transfer_time'],
         'flight':rec['min_r_ms'],'prolonged_unloading':rec['worst_weak_ms']}.get(goal,rec['peak_ms'])
    near=np.arange(max(3,ref-18),min(1201,ref+19))
    frames=np.unique(np.r_[np.arange(300,1201,5),near])
    act=np.ones(len(frames))/len(frames)
    if goal in ('tilt','upright'):act=softmax(abs(bt[frames,0])/12.*65.)
    elif goal in ('side_exc','side_slide'):act=softmax(abs(Cm[frames,2]-Cm[300,2])/2.*65.)
    elif goal=='impact_peak':act=softmax(bwr[frames]*16.)
    elif goal=='impact_rise':
        val=np.array([bwr[j]-min(bwr[j-6:j]) for j in frames])
        act=softmax(val*20.)
    elif goal not in ('advance','net','steady'):act=softmax(-abs(frames-ref)/5.)
    xc=np.zeros((len(w),4));mc=np.zeros((len(w),2));flex=np.zeros(len(w))
    delta_force=[];fr_err=[]
    magnetic=np.pad(g['M'],((0,0),(0,1)))
    volume=h.prod()/8*1e-9
    for i,weight in zip(frames,act):
        if weight<1.e-9:continue
        v=(3*u[i]-4*u[i-1]+u[i-2])/2
        p=(N@(g['x']+u[i])[nodes]).reshape(-1,3)
        F=np.einsum('eia,qib->eqab',(g['x']+u[i])[nodes],Dx).reshape(-1,3,3)
        vel=(N@v[nodes]).reshape(-1,3)
        vy=vel[:,1]
        pp=1.04e8*volume*np.maximum(0.,.36-p[:,1,None]-dz*F[:,1,1,None])**2
        pp*=1.-.65*vy[:,None]/np.hypot(.03,vy[:,None])
        normal=np.sum(w[:,5:9]*pp,axis=1)
        delta_force.append(abs(sum(normal)-t[i,7])/W[i])
        speed=np.sqrt(np.sum(vel[:,[0,2]]**2,axis=1)+.005**2)
        friction=-.52*vel[:,0]/speed
        fr_err.append(abs(normal@friction-t[i,10])/W[i])
        arm=(p-Cm[i])*.001
        contact_roll=goal in ('tilt','upright')
        if contact_roll:
            contact=arm[:,2]*np.sign(bt[i,0])
        elif goal in ('side_exc','side_slide'):
            contact=.52*vel[:,2]/speed*np.sign(Cm[i,2]-Cm[300,2])
        elif goal in ('impact_peak','impact_rise','loaded_transfer'):
            contact=-np.ones(len(w))
        elif goal in ('flight','prolonged_unloading'):
            contact=np.ones(len(w))
        else:
            drag=.52*(normal@((vel[:,2]**2+.005**2)/speed**3))
            contact=friction/max(1.,drag)
        xc+=weight*pp*contact[:,None]
        B,G=field(p*.001,drive(i*.001))
        did=np.einsum('eia,qib->eqab',v[nodes],Dx).reshape(-1,3,3)
        for j in range(2):
            M=F@magnetic[j]
            force=np.einsum('nij,ni->nj',G,M)
            moment=np.cross(M,B)+np.cross(arm,force)
            if contact_roll:
                val=-moment[:,0]*np.sign(bt[i,0])
            elif goal in ('side_exc','side_slide'):
                val=-force[:,2]*np.sign(Cm[i,2]-Cm[300,2])
            elif goal in ('impact_peak','impact_rise','loaded_transfer'):
                val=force[:,1]
            elif goal in ('flight','prolonged_unloading'):
                val=-force[:,1]
            else:
                # Signed local power includes orientation/extension and spatial field terms.
                val=np.sum(B*(did@magnetic[j])*1e3+force*vel,axis=1)
            mc[:,j]+=weight*val*volume
        strain=F.transpose(0,2,1)@F-np.eye(3)
        flex+=weight*np.sum(strain**2,axis=(1,2))
    assert max(delta_force)<.01 and max(fr_err)<.03,('pressure verification',max(delta_force),max(fr_err))
    def component(index,values):
        z=np.zeros((12288,9));z[ix,index]=values
        scale=abs(z).max()
        if scale<1.e-18:return None
        return z/scale
    zc=component(slice(5,9),xc)
    zm=component(slice(1,3),mc)
    zf=component(0,flex)
    # Independent coordinates, no fixed allocation of the final radius to any part.
    if zc is None:zc=zf
    if zm is None:zm=component(slice(1,3),np.stack([flex,flex],1))
    outer=pullback(name,zc)[0];inner=pullback(name,zm)[1:]
    if np.linalg.norm(outer)<1.e-13:outer=pullback(name,zf)[0]
    raw=np.stack([outer,*inner])
    facts=dict(seed=name,goal=goal,focused_ms=int(ref),frames=len(delta_force),
               shell_channel='contact' if zc is not zf else 'strain',
               max_N_discrepancy_W=float(max(delta_force)),max_friction_discrepancy_W=float(max(fr_err)),
               design_gradient=False,normal_smoothing_mm=2.,hashes=[m.sha(e) for e in raw])
    return raw,facts

def basis_for(name,goal):
    stem=name+'_'+goal
    store=L/'modes'/(stem+'.npz')
    note=S/'directions'/(stem+'.json')
    if store.exists() and note.exists():
        rec=load_json(note);raw=m.load(store)['raw']
        assert [m.sha(z) for z in raw]==rec['hashes']
    else:
        raw,rec=material_basis(name,goal)
        m.pack(store,raw=raw)
        dump(note,rec)
    return raw
def charts(name,goal):
    d,a,r=m.restore(name)
    raw=basis_for(name,goal)
    obj=[Chart(i,a[i],v) for i,v in enumerate(raw)]
    return d,a,r,obj
def deform(params,x):
    d,a,r,objs=params
    out=[];meas=[];coords=[]
    for i,c in enumerate(objs):
        dist=float(x[i])*.01
        if abs(dist)<1e-12:
            out.append(c.f);meas.append(dict(part=i,rms=0.,peak=0.,level=0.,volume_error=0.));coords.append(0.)
            continue
        assert c.speed>1e-18
        new,info=c.repair(dist/c.speed)
        stats=c.measure(new)
        coords.append(np.sign(dist)*stats['rms']/.01)
        meas.append(dict(part=i,**stats,**info))
        out.append(new)
    pose=dict(d,angles=(np.array(d['angles'])+x[3:]*.2).tolist())
    corrected=np.r_[coords,np.deg2rad(np.array(pose['angles'])-d['angles'])/np.deg2rad(.2)]
    return pose,np.stack(out),meas,corrected
def repaired(name,params,x,radius,angle_limit=2.):
    cap=180. if name[0]=='H' and angle_limit==36. else (12. if name[0]=='C' else 2.)
    assert name==params[2]['id'] and .0<radius<=cap and np.isfinite(x).all()
    assert np.shape(x)==(5,) and np.linalg.norm(x)>1e-9
    scale=min(1.,.996*radius/np.linalg.norm(x));log=[]
    for turn in range(9):
        pose,fields,parts,actual=deform(params,np.array(x)*scale)
        geo=m.inspect(pose,fields)
        why=[];peak=max(p['peak'] for p in parts);rr=np.linalg.norm(actual)
        if not geo['ok']:why.append(geo['reason'])
        if peak>.13:why.append('local_motion')
        if max(abs(actual[3:]*.2))>angle_limit:why.append('angles')
        if rr>radius:why.append('outside_radius')
        if not why:
            try:tb=remap(name,fields)
            except (ValueError,AssertionError):why.append('frozen_lattice')
        log.append(dict(scale=scale,r=rr,peak=peak,fail=why))
        if not why:
            assert abs(geo['gel']-params[2]['geometry']['gel'])<1.e-5
            np.testing.assert_allclose(geo['cores'],params[2]['geometry']['cores'],rtol=0,atol=3.e-6)
            assert pose['Q']==params[0]['Q'] and pose['tilt_deg']==params[0]['tilt_deg']
            return dict(pose=pose,fields=fields,geo=geo,parts=parts,x=actual,scale=scale,
                        radius=radius,r=rr,log=log,table=tb)
        scale*=min(.995*radius/max(rr,1e-12),.1275/max(peak,1.e-10),
                    .54 if set(why)-{'outside_radius','local_motion'} else .994)
        if scale<.008:break
    raise ValueError(('static repair unavailable',name,log))
if __name__=='__main__':
    name,goal=sys.argv[1:3]
    z=charts(name,goal)
    print('mode strengths',[v.speed for v in z[3]])
    case=repaired(name,z,np.array([.42,.45,-.40,.40,-.4]),1.)
    print('static test only',case['x'],case['r'],case['geo']['min_gap'],case['log'])
