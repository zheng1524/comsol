"""Nominal/tilted 3D independent runs. A cached prefix only resumes with identical physics."""
from selection import *
from measure import *
from geometry import rigid
from scipy.spatial import cKDTree

def label(tag,ground,tilt=0):
    return tag+'_3'+ground+('' if not tilt else f'{int(tilt):+d}')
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

def observe(m,y,name,span):
    x,r=y['x'],y['R']
    y['ok']='failure' not in y
    y['steps']=int(y.get('failure',STEPS))
    y['cm']=(np.einsum('n,tni->ti',m.mass,x)+np.einsum('d,tdi->ti',m.mb,r[:,:,0]))/m.total
    p=m.P
    px=np.clip((p[:,0]*.17).astype(int),0,16)
    pz=np.clip(((p[:,2]+12)/6).astype(int),0,3)
    seg=np.clip((p[:,0]*.16).astype(int),0,15)
    values=[reactions(x[i],y['v'][i],r[i],arrays(m),i*STRIDE,px,pz,seg) for i in range(len(x))]
    y['pressure'],pp,ll=map(np.stack,zip(*values))
    np.testing.assert_allclose(pp.sum((1,2)),y['pressure'].sum(1),atol=1e-7)
    checks,info,extra=hard_check(m,y)
    res=summarize(m,y,span,checks)
    save_track(OUT/'tracks'/(name+'.npz'),m,y,patch=pp,length=ll,**extra)
    res.update(info)
    if not y['ok']:
        st=y['stats']
        res.update(det=[st[:,0].min(),st[:,1].max()],penetration=st[:,2].max(),slips=st[:,3:5].max(0),
                   flipped=bool((r[:,:,4,1]<=0).any()))
    return res

def run3(tag,ground,tilt=0,fields=None,d=None):
    name=label(tag,ground,tilt)
    path=OUT/'solid'/(name+'.json')
    if d is None:d=get(tag)['z']
    key=digest([physics,d,ground,tilt])
    if path.exists():
        row=read(path)
        assert row['key']==key
        return row
    if fields is None:fields=decode(d)[0]
    geo=inspect(fields,d['Q'])
    assert geo['ok']
    m=Grid(d,S['mu'][ground],fields,tilt)
    y=integrate(m,name,key)
    row=observe(m,y,name,geo['spans'][0])
    row.update(name=name,id=tag,ground=ground,tilt=tilt,key=key,grid=m.info(),completed=now())
    put(path,row);log(name,row['D'],row['issues'],row['roll_peak'])
    return row

def dual(tag,tilt=0,fields=None,d=None):
    with ThreadPoolExecutor(2) as pool:
        return list(pool.map(lambda g:run3(tag,g,tilt,fields,d),S['mu']))

if __name__=='__main__':
    with exclusive():
        for tag in freeze()['chosen']:dual(tag)
