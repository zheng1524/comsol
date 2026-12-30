"""Cheap forward-only crossovers. No calls to production dispatch or commercial solver."""
import os,sys,math,time,hashlib,concurrent.futures,traceback,io,csv
from kernel import *
for k in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS'):os.environ[k]='1'
import numpy as np
import psutil
from pathlib import Path
K=compile_kernel()
NOW=time.time()
def drive(code):
    wave,period,boot=code[0],int(code[1:-1]),code[-1]
    assert wave in 'USLME' and period in (120,150) and boot in 'RPXY'
    per=round(period/K.DT)
    j=np.arange(per*8+1);t=j/per
    parked=boot in 'PX';ys=boot in 'PY'
    ph=2*math.pi*np.maximum(0.,t-2)
    if not parked:ph=2*math.pi*t
    a=np.minimum(1.,np.maximum(0.,t-2))
    amp=np.ones_like(t) if parked else a*a*(3-2*a)
    x,y=(np.cos(ph),np.sin(ph)) if not ys else (-np.sin(ph),np.cos(ph))
    d=np.zeros((len(t),4))
    d[:,0]=x*amp;d[:,1]=y*amp
    # At (50,10,0), Bx:k and By:2k. The rotor rotates CW, while B here turns CCW.
    k=1.22*25**3/(3*105**3)
    if wave=='S':d[:,3]=1.
    elif wave in 'EM':d[:,:2]*=np.array([1.,2.])*(k if wave=='E' else K.B0/math.sqrt(2.5))
    else:d[:,:2]*=K.B0 if wave=='U' else k*math.sqrt(2.5)
    g=K.G0*np.minimum(1.,j/2500.)
    if code=='U120R':
        # Python and LLVM trig may differ by one ulp. Use the original evaluated loads.
        for m in range(len(d)):d[m,:3],g[m]=K.loads(m)
    return per,d,g
def compact(y):
    with io.StringIO() as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow(['ms','X_mm','Y_mm','Z_mm','battery_roll_rad','pcb_roll_rad','pcb_up','battery_up','N_over_W','Vx_mm_s','friction_work'])
        for j,v in enumerate(y):
            w.writerow([3*j,*['%.15g'%q for q in v[:7]],*(['%.15g'%q for q in (v[7],v[8]*1000,v[9])] if j<len(y)-1 else ['','',''])])
        return f.getvalue()
def get_grid(n):
    import common as c
    with np.load(L/(n+'.npz')) as ar:args=[ar['arr_'+str(i)] for i in range(15)]
    for i in (3,12):args[i]=args[i].item()
    sig=c.digest([c.sha(x) if isinstance(x,np.ndarray) else x for x in args])
    meta=js(BASE/'inputs'/(n+'.json'))
    assert sig==meta['grid'] and args[12]==.52
    return tuple(args[:13]),args[13],args[14],meta
def assess(y,per):
    p=per//125;j=4*p
    x=y[:,0];n=y[j:-1,7];u=y[j:,2]-y[j,2]
    dx=np.diff(x[2*p::p]);q=np.diff(x[2*p:])
    assert len(y)==8*p+1 and len(dx)==6 and np.isfinite(y).all()
    late=dx[-4:];D=(x[-1]-x[j])/4
    assert abs(late.mean()-D)<1e-8
    # Match phase endpoints in true time by linear interpolation on the 3-ms output.
    s=j+np.arange(17)*p/4
    ph=np.diff(np.interp(s,np.arange(len(x)),x)).reshape(4,4).mean(0)
    assert abs(ph.sum()-D)<1e-9
    return dict(D4_mm=D,tilt2=np.mean(y[j:,3:5]**2),drift2_mm2=np.mean(u**2),
        weak2=np.mean(np.maximum(0.,.1-n)**2),S6_mm=x[-1]-x[2*p],v4_mm_s=D/(p*.003),v6_mm_s=dx.mean()/(p*.003),
        forward6_mm=q[q>0].sum(),back6_mm=-q[q<0].sum(),cycles=dx.tolist(),phases4=ph.tolist(),min4=late.min(),
        weak_frames=int((n<.1).sum()),side_peak4_mm=max(abs(u)),low_support4=min(n),peak4=max(n),
        peak_pcb_deg=np.max(np.abs(y[:,4]))*180/math.pi,peak_rigid_deg=np.max(np.abs(y[:,3:5]))*180/math.pi,
        upright=bool(y[:,5:7].min()>0),sampled_support=n.mean(),peak_z6_mm=np.max(abs(y[2*p:,2]-y[2*p,2])))
def run(token):
    n,code=token.split('-');out=BASE/'runs'/(token+'.json');trace=BASE/'traces'/(token+'.csv')
    if out.exists():
        assert js(out)['physics']==key and js(out)['trace_sha']==sha(trace)
        return js(out)
    assert len(list((BASE/'runs').glob('*.json')))<46
    A,x,r,meta=get_grid(n)
    per,d,g=drive(code)
    start=time.time()
    print('start',token,psutil.virtual_memory().available//2**20,'MiB',flush=True)
    step,data,stats,mon=K.solve(x,r,A,d,g,2*per,125)
    t=time.time()-start
    assert step==8*per,(token,step,'invalid determinant')
    v=assess(data,per)
    outrow=dict(name=n,code=code,physics=key,grid=meta['grid'],steps=step,elapsed_s=t,**v,
         min_J=stats[0],max_J=stats[1],depth=stats[2],max_bond=max(stats[3:5]),min_load=mon[0],
         peak_load=mon[1],peak_ms=mon[2]*K.DT,mean_load=mon[3]/(6*per),peak_rigid_full_deg=math.degrees(mon[4]),
         unsupported_steps=int(mon[5]),weak6_full=mon[6]/(6*per))
    if code=='U120R' and meta['old_outputs']:
        pred=meta['old_outputs'];err=np.abs(np.array(list(v.values())[:len(pred)])-pred)
        print(token,'old response errors',err,flush=True)
        outrow['reference_error']=err.tolist()
        assert err[0]<1.e-6 and max(err[1:],default=0.)<1.e-8
        if (L/(n+'_ref.npy')).exists():
            e=float(np.max(np.abs(np.load(L/(n+'_ref.npy'))-data[:,:3])))
            assert e<1e-6,e
            outrow['reference_max_COM_mm']=e
    outrow['flags']=[k for k,b in dict(J=.5<stats[0] and stats[1]<1.6,depth=stats[2]<.25,bond=max(stats[3:5])<1.,
          upright=v['upright'],angle=outrow['peak_rigid_full_deg']<=12.,side=v['side_peak4_mm']<=2.,
          mean_load=.8<outrow['mean_load']<1.2).items() if not b]
    import common as c
    c.write(trace,compact(data));outrow['trace_sha']=sha(trace)
    c.put(out,outrow)
    print(token,'D drift2 weak2 peak',*(round(v[k],8) for k in ('D4_mm','drift2_mm2','weak2','peak4')),
          'flags',outrow['flags'],round(t,1),'s',flush=True)
    return outrow
key=hashlib.sha256((derived()+Path(__file__).read_text(encoding='utf8').split('def assess(')[0]).encode()).hexdigest()
if __name__=='__main__':
    assert __debug__
    jobs=sys.argv[2:];workers=int(sys.argv[1])
    assert 0<workers<=4 and len(set(jobs))==len(jobs)
    (BASE/'runs').mkdir(exist_ok=True);(BASE/'traces').mkdir(exist_ok=True)
    # Keep the other two slots for the dense support readout.
    assert len(set(p.stem for p in (BASE/'runs').glob('*.json'))|set(jobs))<=46
    if not (L/'t0').exists():(L/'t0').write_text(str(time.time()))
    for i in range(0,len(jobs),workers):
        assert time.time()-float((L/'t0').read_text())<4800
        with concurrent.futures.ThreadPoolExecutor(max_workers=workers) as pool:
            list(pool.map(run,jobs[i:i+workers]))
