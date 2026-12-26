"""Feasible moves on actual surfaces. Four measurements do not identify a voxel gradient."""
from native import *
from surface import area_samples,surface_displacement,project
from copy import deepcopy
PARTS=['shell','cores','pcb','battery']
PLAN=OUT/'plans'
def body_basis(a):
    x,y,z=XYZ.T
    left=np.clip((x-50)/7,0,1)*np.clip((98-x)/4,0,1)
    taper=np.clip((y-BASE)/1.5,0,1)*np.clip((18-y)/1.7,0,1)*np.clip((12-abs(z))/1.5,0,1)
    w=(left*taper).reshape(SH)
    v=(np.sin((x-51)*np.pi/23)+.19*z/10).reshape(SH)*w
    # Positive level set means material. Suppress changes far from the interface.
    norm=np.sqrt(sum(g*g for g in np.gradient(a[0],H))).clip(.25,1.4)
    return v*norm,w*norm
def core_basis(a):
    out=[]
    for i,f in enumerate(a[1:]):
        scale=np.sqrt(sum(g*g for g in np.gradient(f,H))).clip(.25,1.4)
        out.append((1-2*i)*scale*(1+.26*Z[None,None,:]/6.5))
    return out
def move(d,a,c):
    q=deepcopy(d);u=list(a);repair={}
    if c[0]!=0:
        v,w=body_basis(a)
        raw=a[0]+v*c[0]
        def fixed(t):return demould(raw+w*t)
        t=brentq(lambda t:volume(fixed(t))-TARGETS[0],-.3,.3,xtol=1e-9)
        u[0]=fixed(t)
        repair.update(shell_shift=t,shell_raw_mm3=volume(raw)-TARGETS[0],shell_field_fix_mm=abs(u[0]-raw).max())
    if c[1]!=0:
        raw=[f+c[1]*v for f,v in zip(a[1:],core_basis(a))]
        corrected,t=level([demould(f) for f in raw],2800.)
        u[1:]=corrected
        repair.update(core_shift=t,core_raw_mm3=sum(map(volume,raw))-2800,core_field_fix_mm=max(abs(x-y).max() for x,y in zip(raw,u[1:])))
    if c[2]!=0:q['Q'][1]=(np.array(q['Q'][1])+c[2]*np.array([.94,0.,.34])).tolist()
    if c[3]!=0:
        q['Q'][0]=(np.array(q['Q'][0])+c[3]*np.array([-.55,.39,.44])).tolist()
        q['tilt_deg']=(np.array(q['tilt_deg'])+np.rad2deg(c[3]*np.array([.08,-.09]))).tolist()
    assert q['angles']==d['angles']
    return q,u,repair
def markers(d):
    bat,pcb=surfaces(d)
    # Rim and disk face midpoints are equally spaced in angle and distance.
    w=np.r_[np.full(108*11,2*np.pi*5*2.5/(108*11)),
        np.tile(np.repeat(np.arange(.125,5,.25)*.25*2*np.pi/108,108),2)]
    sides=2*sum(DIM[i]*DIM[(i+1)%3] for i in range(3))
    return [(pcb,np.full(len(pcb),sides/len(pcb))),(bat,w)]
class Measure:
    def __init__(self,name):
        self.name=name
        self.d,self.a,self.meta=restore(name)
        self.shell=[area_samples(f) for f in self.a]
        self.dev=markers(self.d)
        self.area=sum(w.sum() for _,w in self.shell+self.dev)
    def delta(self,q,b,reverse=False):
        z=[];stats=[]
        for i,((p,w),f,v) in enumerate(zip(self.shell,self.a,b)):
            if v is f or np.array_equal(v,f):dv=np.zeros(len(w))
            else:dv=surface_displacement(f,v,p)
            z.append(dv*np.sqrt(w/self.area))
            rms=w@(dv**2);peak=abs(dv).max();area=w.sum()
            if reverse and peak>0:
                r,y=area_samples(v);du=surface_displacement(v,f,r)
                rms+=y@(du**2);peak=max(peak,abs(du).max());area+=y.sum()
            stats.append(dict(part=['shell','core1','core2'][i],area=w.sum(),rms=np.sqrt(rms/area),peak=peak,
                   delta_mm3=volume(v)-volume(f),add=p[dv.argmax()],remove=p[dv.argmin()]))
        for i,((p,w),(r,_)) in enumerate(zip(self.dev,markers(q))):
            u=r-p
            ds=np.linalg.norm(u,axis=1)
            z.append((u*np.sqrt(w[:,None]/self.area)).ravel())
            stats.append(dict(part=['PCB','battery'][i],area=w.sum(),rms=np.sqrt(w@(ds**2)/w.sum()),peak=ds.max()))
        return np.concatenate(z),stats
    def trial(self,c,rev=False):
        q,b,r=move(self.d,self.a,c)
        u,parts=self.delta(q,b,rev)
        rms=np.sqrt(sum(t['rms']**2*t['area'] for t in parts)/self.area)
        return u,q,b,dict(coefficients=c,rms=rms,peak=max(t['peak'] for t in parts),parts=parts,repair=r)
    def scaled(self,c,goal,saveas=None):
        c=np.asarray(c,dtype=float).copy()
        for n in range(6):
            u,q,b,r=self.trial(c,True)
            if r['rms']<1e-8:raise ValueError('zero direction')
            if abs(r['rms']/goal-1)<.016:break
            c*=np.clip(goal/r['rms'],.2,4)
        g=inspect(q,b)
        r.update(goal=goal,geometry=g,metric_norm=np.linalg.norm(u))
        if saveas:
            assert g['ok'] and r['peak']<=P['max_surface_mm'] and abs(r['rms']/goal-1)<.04,(saveas,g.get('reason'),r['peak'],r['rms'])
            save(saveas,q,b,g,parent=self.name,source='geometric_trial',move=r)
        return c,u,r
def directions(parent,j):
    folder=PLAN/f'R{j}_directions.json'
    if folder.exists():return read(folder)
    m=Measure(parent);rows=[];vectors=[]
    for k,key in enumerate(PARTS):
        tag=f'R{j}_{key}';v=np.eye(4)[k]*[.048,.042,.062,.085][k]
        target=P['probe_RMS_mm'] if k!=1 else .013
        c,u,info=m.scaled(v,target,tag)
        build(tag);vectors.append(u)
        rows.append(dict(name=tag,dir=key,**info))
        log('probe',tag,info['rms'],info['peak'])
    Hm=np.stack(vectors);M=Hm@Hm.T;cond=np.linalg.cond(M)
    assert cond<3.
    doc=dict(parent=parent,design=restore(parent)[2]['key'],fixed=filehash(FIXED),
        at=now(),rows=rows,M=M,condition=cond,method='actual signed surface displacements + device point vectors',round=j)
    put(folder,doc)
    return read(folder)
if __name__=='__main__':directions(read(OUT/'selection.json')['selected'],1)
