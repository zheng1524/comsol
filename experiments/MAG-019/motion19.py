"""Evaluate directed gait and a virtual inspection task using only COMSOL states."""
from engine19 import *
import io,hashlib
ROT=np.array([[1.,0.,0.],[0.,0.,-1.],[0.,1.,0.]])
assert np.linalg.det(ROT)==1.
PROBE=OUT/'probe';PROBE.mkdir(exist_ok=True)
PRIOR=('V01','HA','HB')
TESTS=[(6,.25,2.5),(3,.25,2.5),(12,.25,2.5),(6,.125,2.5),(6,.5,2.5),(6,.25,1.25),(6,.25,5.)]

def table(p):
    return np.genfromtxt(p,delimiter=',',names=True)
def trajectory(n,prior=False):
    base=OLD/'results' if prior else OUT
    m=read(base/'metrics'/(n+'.json'))
    src=base/'traces'/(n+'.csv')
    assert m['solved'] and m['trace_sha']==sha(src)
    t=table(src);T=m['rig']['T']
    np.testing.assert_array_equal(t['ms'],np.arange(1+T*(m['full']['periods']+2)))
    return t[2*T:],T,m
def board(n,prior=False):
    t,T,m=trajectory(n,prior)
    src=OLD/'local'/'native'/n if prior else JOB/n
    directory=PROBE/'MAG018' if prior else PROBE
    directory.mkdir(exist_ok=True)
    file=directory/(n+'.csv')
    if not file.exists():
        # Recover the PCB centroid and normal in world coordinates with no additional solve.
        g=load(src/'input.npz')
        meta=read((OLD/'results' if prior else OUT)/'native'/(n+'.json'))
        assert sha(src/'input.npz')==meta['mesh_sha']
        assert sha(src/'batch.log')==m['timing']['log_sha']
        with np.load(src/'motion.npz') as r:
            cut=slice(2*T,None);u=r['u'][cut].reshape(len(t),3,-1).transpose(0,2,1)*1.e-6
            R=r['pcb'][cut]
            np.testing.assert_allclose(r['cm'][cut],np.c_[t['X'],t['Y'],t['Z']],rtol=0,atol=1e-8)
        N=mesh.grid(g,g['pcb'])
        center=(N@u.transpose(1,0,2).reshape(len(g['x']),-1)).reshape(len(g['pcb']),len(t),3).mean(0)
        center+=g['pcb'].mean(0)+mesh.OFS
        np.testing.assert_allclose(obs.fit(g,g['pcb'],u)[0],R,rtol=0,atol=1e-8)
        up=R[:,:,1]@ROT.T
        z=np.c_[np.arange(len(t)),center@ROT.T,up]
        buf=io.StringIO()
        np.savetxt(buf,z,delimiter=',',fmt='%.12g',header='dt,x,y,z,nx,ny,nz',comments='')
        write(file,buf.getvalue())
        put(file.with_suffix('.json'),dict(case=n,log=m['timing']['log_sha'],trace=m['trace_sha'],probe=sha(file)))
    rec=read(file.with_suffix('.json'));assert rec['log']==m['timing']['log_sha'] and rec['probe']==sha(file) and rec['trace']==m['trace_sha']
    b=table(file)
    np.testing.assert_array_equal(b['dt'],np.arange(len(t)))
    np.testing.assert_allclose(b['nz'],t['up'],atol=1.e-8)
    np.testing.assert_allclose(b['nx']**2+b['ny']**2+b['nz']**2,1.,atol=1.e-8)
    return b

def union_length(x,xmax):
    # Intersect the union of 1 mm footprints with forward ground gained.
    if xmax<=0 or not len(x):return 0.
    end=length=0.
    for m in np.sort(x):
        a=max(m-.5,end,0.);b=min(m+.5,xmax)
        if b>a:length+=b-a;end=b
    return length
def windows(b,dt=6,tol=.25,half_width=2.5):
    # A sight line is just a geometric proxy. It ignores occlusion, optical path and camera hardware.
    valid=(b['nz']>.5)&(b['z']<30.)
    p=np.c_[b['x'],b['y']]
    aim=p+((30.-b['z'])/b['nz'].clip(.5))[:,None]*np.c_[b['nx'],b['ny']]
    aim-=p[0]
    w=np.lib.stride_tricks.sliding_window_view(aim,dt+1,axis=0)
    # Conservative bound on the diameter of the ray footprint, sampled every millisecond.
    blur=np.linalg.norm(np.ptp(w,axis=2),axis=1)
    lane=(abs(w[:,1]).max(1)<=half_width)&np.lib.stride_tricks.sliding_window_view(valid,dt+1).all(1)
    good=lane&(blur<=tol)
    return w,good,lane,blur
def readout(b,progress,dt=6,tol=.25,half_width=2.5):
    w,good,lane,blur=windows(b,dt,tol,half_width)
    return dict(exposure_ms=dt,tolerance=tol,lane_halfwidth=half_width,
        coverage=union_length(w[good,0].mean(1),progress),good_fraction=good.mean(),
        blur_p50=np.median(blur),blur_p90=np.percentile(blur,90),lane_fraction=lane.mean())
def motion(t,T):
    assert (len(t)-1)%T==0
    k=(len(t)-1)//T
    x=t['X']-t['X'][0];y=t['Z'][0]-t['Z']
    inc=np.c_[np.diff(x),np.diff(y)];length=np.linalg.norm(inc,axis=1).sum()
    X=x[-1];Y=y[-1];eps=max(length,1.e-12)
    psi=t['yaw'][0]-t['yaw']
    ax=np.diff(t['bx'][::T]);ay=-np.diff(t['bz'][::T])
    sx=np.diff(x[::T]);sy=np.diff(y[::T])
    n=np.hypot(sx,sy)
    # Within a cycle, remove only the line joining start to finish. This leaves true oscillation.
    def sweep(d):
        w=np.stack([d[j*T:(j+1)*T+1] for j in range(k)])
        return np.ptp(w-w[:,0,None]-np.arange(T+1)/T*(w[:,-1]-w[:,0])[:,None],axis=1)
    return dict(steps=k,X=X,Y=Y,ground_mm=np.hypot(X,Y),length=length,straight=np.hypot(X,Y)/eps,
        Ex=X/eps,Ey=Y/eps,world_x=X/k,world_y=Y/k,forward=ax.mean(),left=ay.mean(),
        min_u=min(ax),min_x=min(sx),min_net=min(n),passed_mm=int((n>=1).sum()),
        min_signed=min(min(sx),min(ax)),last_x=sx[-1],last_u=ax[-1],
        back=np.maximum(-inc[:,0],0.).sum()/k,
        residual_X=max(sweep(x)),residual_Y=max(sweep(y)),
        yaw=psi[-1],heading=max(abs(t['yaw'])),roll=max(abs(t['roll'])),pitch=max(abs(t['pitch'])),
        peak=max(t['N_by_W']),thin=int(np.sum(t['N_by_W']<.05)),
        tip_step=abs(psi[-1]-psi[-1-T]),drift=max(abs(y)))
def analyse(n,prior=False,probe=True):
    t,T,m=trajectory(n,prior)
    b=board(n,prior) if probe else None
    k=(len(t)-1)//T
    items=[];sensitivity=[]
    windows=[('full',0,k),('late',2 if k>=4 else 1,k)]+[('cycle'+str(i+1),i,i+1) for i in range(k)]
    for label,i,j in windows:
        mark=slice(i*T,j*T+1)
        d=motion(t[mark],T)
        item=dict(name=n,root=m['root'],level=m['level'],window=label,T=T,
            height=m['rig']['h'],source_x=m['rig']['x'],fail=' '.join(m['fail']),**d)
        if b is not None and label in ('full','late'):
            for a in TESTS:
                # Primary task coordinates are fixed at drive start.
                # Late readout is evaluated against its own start only as a secondary diagnostic.
                r=readout(b[mark],d['X'],*a)
                if a==TESTS[0]:item.update(r)
                sensitivity.append(dict(name=n,window=label,**r))
        items.append(item)
    return items,sensitivity
def history():
    summary=[];cap=[]
    for f in sorted((OLD/'results'/'metrics').glob('*.json')):
        if read(f)['solved']:
            v,s=analyse(f.stem,True,f.stem in PRIOR);summary+=v;cap+=s
    savecsv(OUT/'historical.csv',[{k:r.get(k,'') for k in dict.fromkeys(k for x in summary for k in x)} for r in summary])
    savecsv(OUT/'sensitivity.csv',cap)
    r=[x for x in summary if x['window']=='full']
    print('archived',len(r),'cases')
    for q in r:
        if q['name'] in PRIOR:print(q['name'],{k:round(q[k],4) for k in ('X','Y','length','straight','Ex','residual_X','residual_Y','coverage','good_fraction','blur_p50','lane_fraction')})
if __name__=='__main__':history()
