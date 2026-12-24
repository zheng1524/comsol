from account import *
from measure import *
from metrics import *
from geometry import inspect,decode,rigid
from concurrent.futures import ThreadPoolExecutor
def integrate(m,name,key):
    dest=LOC/(name+'.npz');tmp=LOC/(name+'_part.npz')
    if dest.exists():
        y=load(dest);assert str(y['key'])==key
        return y
    z=None;n=0
    if tmp.exists():
        z=load(tmp)
        assert str(z['key'])==key and np.array_equal(z['x'][0],m.x0) and np.array_equal(z['R'][0],m.R0)
        n=int(z['steps'])
    def pulse(j,x,v,r,st):
        log(name,j//40,'T',round(st[:,0].min(),5),round(st[:,2].max(),4))
        if j<320:pack(tmp,False,x=x,v=v,R=r,stats=st,stride=STRIDE,steps=j*STRIDE,key=key)
    with charge(name,'F',STEPS-n,prefix_steps=n,key=key) as cost:
        y=run_forward(m,prefix=z,pulse=pulse)
        if 'failure' in y:cost['actual_steps']=y['failure']-n
        pack(dest,False,key=key,**y)
    tmp.unlink(missing_ok=True)
    return y

def hard_check(m,y):
    x,r=y['x'],y['R']
    p=edge(m.fields[0]);p=p[rigid(p,m.c)[2]>=0]
    W=transfer(m.n,m.ids,p)
    floor=(p@m.rotation.T+m.offset)[:,1,None]+W@(x[:,:,1]-m.x0[:,1]).T
    floor=floor.min(0)
    win=grid([[-3,3],[-2],[-4,4]])
    port=(r[:,1,0,1,None]+r[:,1,4]@win.T).min(1)
    rot=r[:,:,3:]
    orth=np.max(abs(rot.swapaxes(-1,-2)@rot-np.eye(3)))
    # Non-neighbour hard exterior points. Thin to one sample per 1 mm voxel.
    sub=np.unique(np.floor(p+.5).astype(int),axis=0,return_index=True)[1]
    a=p[sub];W=W[sub];hits=[]
    for i,u in enumerate(x):
        q=W@(u-m.x0)+a@m.rotation.T+m.offset
        pairs=cKDTree(q).query_pairs(.52,output_type='ndarray')
        if len(pairs) and np.any(np.linalg.norm(a[pairs[:,0]]-a[pairs[:,1]],axis=1)>3.):
            hits.append(i)
    roll=np.rad2deg(np.unwrap(np.arctan2(rot[:,:,2,1],rot[:,:,1,1]),axis=0))
    checks=dict(port=port.min()>0,ortho=orth<1e-8,no_self_warning=not hits)
    info=dict(hard_peak=max(0.,-floor.min()),initial_clearance=floor[0],window_min=port.min(),orth=orth,self_frames=hits,
              roll_peak=np.max(abs(roll),axis=0),roll_by_T=roll[::40],side_by_T=y['cm'][::40,2]-y['cm'][0,2])
    assert floor[0]>=0
    return checks,info,dict(floor=floor,port=port,roll=roll)

from design import *
from archive import outputs,repeated
def base(tag):
    m=model(tag)
    rec=read(path(tag));key=digest([physics,rec['z'],rec['hashes']])
    y=integrate(m,tag,key)
    return m,y,key
if __name__=='__main__' and sys.argv[1:] == ['base']:
    frozen()
    with exclusive(),ThreadPoolExecutor(2) as pool:
        for tag in BASE:fields(tag)
        list(pool.map(base,BASE))
def observe(tag):
    dest=OUT/'runs'/(tag+'.json')
    if dest.exists():return read(dest)
    m,y,key=base(tag)
    if 'failure' in y:
        put(dest,dict(tag=tag,ok=False,key=key,issues=['det_guard'],steps=y['failure']))
        return read(dest)
    x,r,c,st=y['x'],y['R'],y['cm'],y['stats']
    p=m.P
    px=np.clip((p[:,0]*.17).astype(int),0,16)
    pz=np.clip(((p[:,2]+12)/6).astype(int),0,3)
    seg=np.clip((p[:,0]*.16).astype(int),0,15)
    values=[reactions(x[i],y['v'][i],r[i],arrays(m),i*STRIDE,px,pz,seg) for i in range(len(x))]
    y['pressure'],pp,ll,slip=map(np.stack,zip(*values))
    np.testing.assert_allclose(pp.sum((1,2)),y['pressure'].sum(1),atol=1e-7)
    checks,info,extra=hard_check(m,y)
    ratio=y['pressure'].sum(1)/(m.total*G0)
    save_track(OUT/'tracks'/(tag+'.npz'),m,y,patch=pp,length=ll,slip_load=slip,ratio=ratio,**extra)
    q=ratio[160:320];Z=c[160:,2]-c[160,2]
    vals=outputs(c,r,q)
    step=np.diff(c[160::40],axis=0);dist=step[:,0];side=step[:,2]
    weighted=slip[160:320].sum((1,2))/np.maximum(1.e-12,pp[160:320].sum((1,2)))[:,None]
    weighted[q<.01]=0
    drag=weighted.reshape(4,40,4).sum(1)*(STRIDE*DT)
    fast=(abs(side)>.35)&(drag[:,3]>.50)
    sustained=bool((fast[1:]&fast[:-1]&(side[1:]*side[:-1]>0)).any())
    late=dist[2:].mean();early=dist[:2].mean()
    slow=(late<.75*early and early-late>.08) or (dist[-1]<dist[-2]<dist[-3] and dist[-1]<.70*dist.max() and dist.max()-dist[-1]>.08)
    air=st[161:,8].max();bond=st[:,3:5].max(0)
    assert len(x)==321 and (y['v'][0]==0).all() and (r[0,:,1:3]==0).all()
    checks.update(det=st[:,0].min()>.5 and st[:,1].max()<1.6,penetration=st[:,2].max()<.25,bonds=bond.max()<1.,
        support=.8<q.mean()<1.2,finite=np.isfinite(x).all() and np.isfinite(vals).all(),upright=(r[:,:,4,1]>0).all(),
        peak_roll=max(info['roll_peak'])<=12.,flight=air<=2.5,side=abs(Z).max()<=2 and not sustained,
        net=vals[0]>0 and late>0,steady=not slow,geometry=read(path(tag))['geometry']['ok'])
    row=dict(id=tag,key=key,outputs=vals,cycles=dist,late=late,drift=side,total_side=Z[-1],drag=drag,abs_transverse_mm=drag[:,3].sum(),
             peak_vz_mm_s=1000*weighted[:,3].max(),min_ratio=q.min(),below1=(q<.01).sum(),below10=(q<.1).sum(),
             mean_ratio=q.mean(),min_gap=extra['floor'][160:].min(),flight_ms=air,release_max_frame_ms=st[1:161,8].max(),peak_penetration=st[:,2].max(),det=[st[:,0].min(),st[:,1].max()],
             bond=bond,repeat=repeated(trajectory(tag)),checks=checks,issues=[k for k,v in checks.items() if not v],ok=all(checks.values()),
             guard_crossed=[NAMES[i] for i,t in enumerate(frozen()['guard']) if t and vals[i]>=t],grid=m.info(),completed=now(),**info)
    put(dest,row);log(tag,'outputs',vals,'cycles',dist,'issues',row['issues'],'drift',side)
    return row
def pool2(fun,items):
    with ThreadPoolExecutor(2) as pool:return list(pool.map(fun,items))
if __name__=='__main__' and sys.argv[1:] == ['judge']:
    with exclusive():pool2(observe,BASE)

