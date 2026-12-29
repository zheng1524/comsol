"""Two permanent cores only. Work on a recorded trajectory. Angles in the model frame."""
import numpy as np
from pathlib import Path
import csv
from sphere import drive,source,field
from verify_points import basis
from timing import FRAMES_PER_CYCLE, START, LAST, NFRAMES

def states(g,raw,t,cfg):
    N,D,h=basis()
    dv=g['gauss'].reshape(-1,10)[:,1:3]*h.prod()/8*1e-9
    M=np.pad(g['M'],((0,0),(0,1)))
    q=source(cfg['h'],cfg['x'],cfg['z'])
    for row,frame in zip(raw,t):
        xyz=g['x']+row[1:].reshape(3,-1).T*1e-6
        pts=xyz[g['e']]
        p=np.einsum('eia,qi->eqa',pts,N).reshape(-1,3)*.001
        F=np.einsum('eia,qib->eqab',pts,D).reshape(-1,3,3)
        Mnow=F@M.T
        mag=Mnow.transpose(0,2,1)*dv[:,:,None]
        amp=np.linalg.norm(mag,axis=2,keepdims=True)
        unit=np.divide(mag,amp,out=np.zeros_like(mag),where=amp>0)
        src=drive(frame[0],cfg['profile'],cfg['direction'],np.deg2rad(cfg['phase']))
        B,G=field(p,src,q)
        force=np.einsum('nij,nki->nkj',G,mag)
        cm=frame[2:5]/frame[1]
        tq=np.cross(mag,B[:,None,:]).sum(0)[:,2]
        tg=np.cross((p-cm)[:,None,:],force).sum(0)[:,2]
        yield (p,B,force,mag,amp,unit,src,q),np.r_[tq,tg]*1000

def work_increment(a,b):
    # Exact symmetric finite differences. d(m.B) minus explicit time variation.
    p0,B0,f0,m0,l0,n0,s0,q=a
    p1,B1,f1,m1,l1,n1,s1,_=b
    Bmid=(B0+B1)[:,None,:]*.5
    mmid=(m0+m1)*.5
    def dot(x,y):return (x*y).sum((0,2))
    rot=dot(Bmid,(l1+l0)*.5*(n1-n0))
    stretch=dot(Bmid,(n1+n0)*.5*(l1-l0))
    # The sphere field is linear in its source moment. Cross-endpoint terms isolate spatial changes.
    cross10=field(p1,s0,q)[0]
    cross01=field(p0,s1,q)[0]
    space=dot(mmid,(B1-B0+cross10-cross01)[:,None,:]*.5)
    explicit=dot(mmid,(B1-B0-cross10+cross01)[:,None,:]*.5)
    change=dot(m1,B1[:,None,:])-dot(m0,B0[:,None,:])
    np.testing.assert_allclose(rot+stretch+space+explicit,change,rtol=1e-8,atol=1e-13)
    trap=dot((f0+f1)*.5,(p1-p0)[:,None,:])
    return np.column_stack([rot,stretch,space,trap,explicit,change])*1.e6

def compute(w,g,raw,t,mag,cfg):
    ts=[];ws=[];last=None
    for j,(a,tq) in enumerate(states(g,raw,t,cfg)):
        ts.append(tq)
        np.testing.assert_allclose(a[2].sum((0,1)),mag[j,1:4],rtol=1e-5,atol=5e-7)
        if last is not None:ws.append(work_increment(last,a))
        last=a
    ts=np.array(ts);ws=np.array(ws)
    if ts.shape!=(NFRAMES,4) or ws.shape!=(LAST,2,6):
        raise ValueError('Unexpected number of frames for magnetic work')
    edges=range(START,LAST+1,FRAMES_PER_CYCLE)
    windows=[('park',0,START)]
    windows.extend((str(n),i,j) for n,(i,j) in enumerate(zip(edges,edges[1:]),1))
    windows.append(('all6',START,LAST))
    np.savetxt(Path(w)/'torque.csv', np.column_stack([t[:,0],ts,ts[:,:2].sum(1),ts[:,2:].sum(1)]),
        delimiter=',',header='t_s,direct1_mNm,direct2_mNm,gradient1_mNm,gradient2_mNm,direct_sum_mNm,gradient_sum_mNm',comments='')
    names=['rotate','stretch','gradient','gradient_trapezoid','source','delta_mB']
    with (Path(w)/'work_by_cycle.csv').open('w',newline='',encoding='utf-8-sig') as file:
        writer=csv.writer(file)
        writer.writerow(['window','core']+[k+'_net_uJ' for k in names]+[k+'_activity_uJ' for k in names[:3]]+
            ['gradient_trapezoid_abs_diff_uJ','direct_rms_mNm','gradient_rms_mNm'])
        for label,i,j in windows:
            for tag,index in [('1',[0]),('2',[1]),('both',[0,1])]:
                u=ws[i:j,index,:]
                v=ts[i:j+1].reshape(-1,2,2)[:,:,index].sum(2)
                rms=np.sqrt((.5*(v[1:]**2+v[:-1]**2)).mean(0))
                writer.writerow([label,tag,*u.sum((0,1)),*abs(u[:,:,:3]).sum((0,1)),abs(u[:,:,2]-u[:,:,3]).sum(),*rms])
