"""One evaluation, including shape validity, actual resources, all-mass COM and support."""
import time
import numpy as np
from scipy.spatial import cKDTree
from design import CFG,decode,digest
from mpm import advance


def evaluate(p,env="ref",refine=1,dt_scale=1.,cycles=None,drive=1.,mu=None,
             stiffness=1.,payload=1.,ellipse=0.5,shift=0.,save=None,warm=None,viscosity=0.,period=None):
    start=time.perf_counter()
    labels,origins,status=decode(p)
    cfg=CFG
    geom=cfg["cell_m"]
    depth=cfg["depth_m"]
    counts=np.bincount(labels.ravel(),minlength=5)
    friction=cfg["friction"][env] if mu is None else mu
    cycles=cfg["score_periods"] if cycles is None else cycles
    warm=cfg["warm_periods"] if warm is None else warm
    period=cfg["period_s"] if period is None else period
    record=dict(env=env,params=list(map(float,p)),level=len(p),design_sha=digest(labels),
                labels=labels.tolist(),module_origins=origins.tolist(),volumes_mm3=(counts[1:]*geom**2*depth*1e9).tolist(),
                status=status,forwards=0,steps=0,refine=refine,dt_scale=dt_scale,cycles=cycles,
                drive=drive,mu=friction,stiffness=stiffness,payload=payload,ellipse=ellipse,
                shift=shift,warm=warm,viscosity_Pa_s=viscosity,period_s=period)
    if status!="ok":
        return {**record,"wall_s":time.perf_counter()-start}
    dx=geom/refine
    div=2*refine
    yy,xx=np.nonzero(labels)
    samples=(np.arange(div)+0.5)/div
    sx,sy=np.meshgrid(samples,samples)
    x=((xx[:,None]+sx.ravel())*geom).ravel()
    y=((yy[:,None]+sy.ravel())*geom).ravel()
    kind=np.repeat(labels[yy,xx],div**2)
    vol=depth*(geom/div)**2
    mass=np.array(cfg["rho"])[kind]*vol
    mass[kind>=3]*=payload
    E=np.array(cfg["young_Pa"],float)[kind]
    E[kind>=3]*=stiffness
    nu=cfg["poisson"]
    shear=E/(2*(1+nu))
    lame=2*shear*nu/(1-2*nu)
    M=cfg["remanent_M_A_m"]*(kind==2)*np.where(x<cfg["nx"]*geom/2,1.,-1.)
    origin=np.array([0.023+shift*dx,2*dx])
    pos=np.c_[x,y]+origin
    vel=np.zeros_like(pos)
    F=np.tile([1.,0.,0.,1.],(len(x),1))
    C=np.zeros_like(F)
    fpc=cfg["frames_per_cycle"]
    nsub=int(np.ceil(period/(fpc*cfg["dt_s"]*dt_scale/refine)))
    dt=period/(nsub*fpc)
    settle=cfg["settle_periods"]
    t0=(settle+warm)*fpc
    nframe=t0+cycles*fpc
    track,support,fields,strain,last,steps,error=advance(pos,vel,F,C,mass,vol,shear,lame,M,dx,dt,
          period,settle*period,drive*cfg["B_T"],ellipse,cfg["g_m_s2"],friction,nframe,nsub,
          int(0.081/dx),int(0.036/dx),kind>=3,viscosity)
    track=(track[:last+1]-origin)*1e3
    support=support[:last+1]
    floor_x=(np.arange(support.shape[1])*dx-origin[0])*1e3
    com=np.einsum("fpc,p->fc",track,mass)/mass.sum()
    record.update(forwards=1,steps=int(steps),dt_s=dt,particles=len(x),mass_mg=mass.sum()*1e6,
                  module_mg=[mass[kind==k].sum()*1e6 for k in (3,4)],
                  peak_module_strain=float(strain[:last+1].max()),last_frame=int(last))
    if save:
        np.savez_compressed(save,xy_mm=track.astype("f4"),kind=kind,mass_kg=mass,
               support_Ns=support,grid_x_mm=floor_x,field_T=fields[:last+1],com_mm=com,
               time_s=np.arange(last+1)*period/fpc,t0=t0,labels=labels)
    if error:
        record["status"]=["ok","grid_exit","jacobian_limit"][error]
    else:
        stepmm=np.diff(com[t0::fpc,0])
        left=x<np.quantile(x,0.2)
        right=x>np.quantile(x,0.8)
        center=np.abs(x-cfg["nx"]*geom/2)<geom*2
        tail=track[t0:]
        arch=tail[:,center,1].mean(1)-0.5*(tail[:,left,1].mean(1)+tail[:,right,1].mean(1))
        span=tail[:,right,0].mean(1)-tail[:,left,0].mean(1)
        reaction=support[t0+1:]
        total=reaction.sum(1)
        front=np.sum(reaction*(floor_x[None,:]>com[t0+1:,0,None]),axis=1)/np.maximum(total,1e-30)
        front=front.reshape(-1,fpc)
        switches=(front.min(axis=1)<0.4)&(front.max(axis=1)>0.6)
        pairs=cKDTree(track[0]).query_pairs(1000*geom/div*1.001,output_type="ndarray")
        lengths=np.linalg.norm(tail[:,pairs[:,0]]-tail[:,pairs[:,1]],axis=2)
        stretch=float(lengths.max()/(1000*geom/div))
        record.update(step_mm=stepmm.tolist(),mean_mm=stepmm.mean(),cumulative_mm=stepmm.sum(),
             spans_mm=[span.min(),span.max()],arch_range_mm=np.ptp(arch),max_neighbor_ratio=stretch,
             switching_cycles=int(switches.sum()),front_fraction=[front.min(),front.max()],
             flight_frames=int(np.sum(total<1e-4*mass.sum()*cfg["g_m_s2"]*period/fpc)),
             step_spread_mm=np.ptp(stepmm),floor_min_mm=tail[:,:,1].min(),
             arch_amplitudes_mm=np.ptp(arch[1:].reshape(-1,fpc),axis=1).tolist())
        if stretch>1.8 or span.min()<5 or record["flight_frames"] or record["peak_module_strain"]>0.10:
            record["status"]="motion_integrity"
        elif not switches.all() or min(record["arch_amplitudes_mm"])<0.05:
            record["status"]="no_repeated_arch_or_support_exchange"
        elif np.ptp(stepmm)>max(0.08,0.35*abs(stepmm.mean())):
            record["status"]="unsettled"
    record["wall_s"]=time.perf_counter()-start
    return record

