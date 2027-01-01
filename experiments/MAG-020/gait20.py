"""Additional gait checks. Only postprocess recorded traces or exported COMSOL samples."""
from measure20 import np, support, read, OUT, e, REF, MET, savecsv
from movies20 import rep, A, STEP
from seed20 import seed
def kinematics(n):
    # Measure motion relative to a body frame. Rigid translation and rotation
    # leave the PCB-to-core chord sagitta and the chord length invariant.
    g,pos,cm,fwd,t,T=rep.data(n)
    design=read(OUT/'plans'/f'{n}.json')['root']
    assert design in ('K1','K1R')
    markers=np.array([[21.,6.75,0.],[75.,6.8,0.]])
    if design=='K1R':
        markers=markers[::-1].copy()
        markers[:,0]=100.-markers[:,0]
    w=e.mesh.grid(g,markers)
    v=np.array([w@p for p in pos])
    rear,front=v[:,0,:],v[:,1,:]
    chord=front-rear;length=np.linalg.norm(chord,axis=1)
    q=chord/length[:,None]
    _,_,_,u=support(n)
    m=u[::STEP];c=np.column_stack([m[k] for k in ['pcb_X','pcb_Y','pcb_Z']])
    norm=np.column_stack([m[k] for k in ['nx','ny','nz']])
    b=norm-np.sum(norm*q,axis=1)[:,None]*q
    b/=np.linalg.norm(b,axis=1)[:,None]
    sag=np.sum(b*(c-rear),axis=1)
    s=STEP
    out=[dict(case=n,dt_ms=i*s,span=length[i],sagitta=sag[i],rear_Z=rear[i,2],front_Z=front[i,2])
         for i in range(len(pos))]
    return out
def events(n,body=None):
    t,T,m,u=support(n)
    nc=(len(t)-1)//T
    records=[]
    for label,i,j in [('full',0,nc),('first2',0,2)]+([('first4',0,4)] if nc>=4 else [])+[(str(k+1),k,k+1) for k in range(nc)]:
        win=slice(i*T,j*T+1)
        a=t[win];b=u[win]
        X=a['X']-a['X'][0];Y=a['Z'][0]-a['Z']
        R=b['rear_W'][1:];F=b['front_W'][1:]
        S=R+F
        dense=S>=.2
        dx=np.diff(X);dy=np.diff(Y)
        k=min(10,len(dx))
        def window(v):
            x=np.convolve(v,np.ones(k),'valid')
            pos=np.argmax(abs(x))
            return x[pos],int(i*T+pos)
        jump,start=window(dx)
        lateral,yloc=window(dy)
        # 1 ms support sample at the endpoint of each interval.
        fw=np.maximum(dx,0.)
        sustain=(S>=.05)&(S<=3.)
        row=dict(case=n,window=label,cycles=j-i,X=X[-1],Y=Y[-1],
                 mean_X=X[-1]/(j-i),min_X=np.min(np.diff(X[::T])),
                 peak=S.max(),pct_on05=100*(S>=.05).mean(),pct_on20=100*dense.mean(),
                 pct_both20=100*np.mean((R>=.2)&(F>=.2)),
                 rear_ms=np.sum(dense&(R>.7*S)),front_ms=np.sum(dense&(F>.7*S)),
                 light_ms=np.sum(S<.05),high_ms=np.sum(S>3.),
                 dX_light=dx[S<.05].sum(),dX_high=dx[S>3.].sum(),
                 dX_between=dx[sustain].sum(),pct_positive_between=100*fw[sustain].sum()/max(fw.sum(),1e-12),
                 dx10_extreme=jump,dx10_start_ms=start,dy10_extreme=lateral,dy10_start_ms=yloc,
                 travel_X=np.abs(dx).sum(),travel_Y=np.abs(dy).sum(),
                 range_Z=np.ptp(a['Y']),tilt_rms=np.sqrt(np.mean(np.rad2deg(np.arccos(b['nz'].clip(-1,1)))**2)),
                 range_pcb_Z=np.ptp(b['pcb_Z']),span_range='',sagitta_range='')
        assert np.isclose(X[-1],row['dX_light']+row['dX_high']+row['dX_between'])
        if body is not None:
            v=body[i*T//STEP:j*T//STEP+1]
            row.update(span_range=np.ptp([p['span'] for p in v]),sagitta_range=np.ptp([p['sagitta'] for p in v]))
        records.append(row)
    return records
def main():
    rows=[];details=[]
    cases=list(REF)+[f.stem for f in sorted(MET.glob('*.json')) if read(f)['solved']]
    for n in cases:
        samples=None
        if n not in REF and read(OUT/'plans'/f'{n}.json')['root'] in ('K1','K1R'):
            samples=kinematics(n)
            details.extend(samples)
        rec=events(n,samples)
        rows+=rec
        r=rec[0]
        print(n,'X, F>3W time, %forward(.05-3W), peak dX10 and dY10',
              np.round([r[k] for k in ('X','high_ms','pct_positive_between','dx10_extreme','dy10_extreme')],3))
    savecsv(OUT/'gait.csv',rows)
    if details:savecsv(OUT/'markers.csv',details)
if __name__=='__main__':main()
