"""Every driven period counts. Compare neighboring placements one coordinate at a time."""
from base18 import *
OPT=read(BASE/'distance18.json')
def gap(a,b):
    return np.abs((np.asarray(a)-np.asarray(b)+180.)%360.-180.)
def polar(v):
    return np.linalg.norm(v,axis=1),np.degrees(np.arctan2(v[:,1],v[:,0]))
def summarize(r):
    spec=r['rig'];n=r['name']
    o=dict(name=n,root=r['root'],level=r['level'],h=spec['h'],x=spec['x'],z=spec['z'],T=spec['T'],boot=spec['boot'],
           solved=r['solved'],physical=False,millimeter=False,repeatable=False,candidate=False,fail=r['fail'])
    if not r['solved']:return o
    q=r['full'];c=np.asarray(q['cycles'])
    assert len(c)==(2 if r['level']=='L' else 6)
    world,aw=polar(c[:,:2]);body,ab=polar(c[:,2:4])
    bend=max(gap(aw[:,None],aw).max(),gap(ab[:,None],ab).max())
    scale=world.max()/max(world.min(),1.e-12)
    vec=c[:,:2].mean(0);mean_angle=np.degrees(np.arctan2(vec[1],vec[0]))
    moving=np.all(c[:,:2]@vec>0)
    mismatch=max(q['angle_error'],gap(aw,ab).max())
    mm=bool(world.min()>=OPT['threshold_mm'])
    flags=dict(heading=q['heading_max']<=OPT['angle_limit_yaw'],yaw=abs(q['yaw_delta'])<=OPT['net_yaw_limit'],
        world_body=mismatch<=OPT['max_world_body_angle'],consistent=bool(moving),
        swing=bend<=OPT['max_angle_deg'],ratio=scale<=OPT['max_cycle_ratio'])
    stable=not r['fail'] and all(flags.values())
    issues=list(r['fail'])+[k for k,v in flags.items() if not v]+([] if mm else ['short'])
    o.update(min_world=world.min(),max_world=world.max(),mean_world=world.mean(),min_body=body.min(),
        min_X=c[:,2].min(),X=q['X'],Z=q['Z'],bx=q['bx'],bz=q['bz'],world_angle=mean_angle,body_angle=q['body_angle'],
        max_heading=q['heading_max'],yaw_change=q['yaw_delta'],roll=r['roll'],peak=r['peak'],effZ=q['effZ'],
        swing=bend,ratio=scale,world_body_deg=mismatch,world=world.tolist(),body=body.tolist(),aw=aw.tolist(),ab=ab.tolist(),
        physical=not r['fail'],millimeter=mm,repeatable=bool(stable),candidate=bool(stable and mm),fail=issues,
        strict_internal=bool(r['strict_internal_steps']),cycles=c.tolist())
    return o
def lane(a):
    return (a['root'],a['x'],a['z'],a['T'])
def index(allrows,level):
    pool={}
    for a in allrows.values():
        if a['level']!=level or a['boot']!='P':continue
        key=(lane(a),a['h'])
        assert key not in pool
        pool[key]=a
    return pool
def region(pool,k,h):
    step=OPT['height_delta_mm']
    trio=[pool.get((k,h+i)) for i in [-step,0,step]]
    if not all(trio):return None
    result=dict(root=k[0],x=k[1],z=k[2],T=k[3],center=h,names=[a['name'] for a in trio],
       observed=all(a['solved'] for a in trio),all_mm=False,spatial=False,qualified=False)
    if not result['observed']:return result
    d=np.array([v['world'] for v in trio])
    # Compare h-1 to h, then h+1 to h, always at the same cycle index.
    diff=np.max(abs(d[[0,2]]/np.maximum(d[1],1.e-12)-1))
    angle=max(np.max(gap(np.array([v[coord] for v in trio])[[0,2]],trio[1][coord])) for coord in ['aw','ab'])
    spatial=bool(diff<=OPT['spatial_fraction'] and angle<=OPT['max_angle_deg'])
    requested=bool(spatial and all(a['millimeter'] for a in trio))
    result.update(minimum=d.min(),max_fraction=diff,max_angle=angle,spatial=spatial,
            all_mm=all(a['millimeter'] for a in trio),targets=requested,physical=all(a['physical'] for a in trio),
            qualified=bool(requested and all(a['candidate'] for a in trio)))
    return result
def regions(pool):
    return [v for k,h in pool if (v:=region(pool,k,h))]
def load_scores():
    return {p.stem:summarize(read(p)) for p in sorted((OUT/'metrics').glob('*.json')) if p.stem[0] in 'LHWV' and p.stem[1:].isdigit()}
def verify_trace(row):
    if not row['solved']:return
    n=row['name'];p=OUT/'traces'/(n+'.csv')
    assert sha(p)==read(OUT/'metrics'/(n+'.json'))['trace_sha']
    t=np.genfromtxt(p,delimiter=',',names=True);T=row['T']
    k=np.arange(2*T,len(t),T)
    q=np.stack([np.diff(t[w][k]) for w in ['X','Z','bx','bz']],axis=1)
    np.testing.assert_allclose(q,row['cycles'],rtol=0,atol=2.e-8)
    np.testing.assert_allclose(np.hypot(q[:,0],q[:,1]),row['world'],rtol=0,atol=2.e-8)
def save_tables(data):
    fields=['name','root','level','h','x','z','T','solved','physical','millimeter','repeatable','candidate',
        'min_world','max_world','mean_world','min_body','min_X','X','Z','bx','bz','world_angle','body_angle',
        'swing','ratio','max_heading','yaw_change','roll','peak','effZ','world_body_deg','strict_internal']
    items=[];periods=[];results={}
    for r in data.values():
        verify_trace(r)
        items.append({**{('magnet_'+f if f in ['x','z'] else f):r.get(f,'') for f in fields},'flags':','.join(r['fail'])})
        if not r['solved']:continue
        for j,(X,Z,x,z) in enumerate(r['cycles']):
            periods.append(dict(name=r['name'],cycle=j+1,world_X=X,world_Z=Z,net=r['world'][j],
                   body_X=x,body_Z=z,body_net=r['body'][j],world_deg=r['aw'][j],body_deg=r['ab'][j]))
    for lev in ('L','H'):
        vals=index(data,lev)
        results[lev]=dict(solved=sum(r['solved'] for r in vals.values()),
            min_1mm=[r['name'] for r in vals.values() if r['millimeter']],
            candidates=[r['name'] for r in vals.values() if r['candidate']],neighborhoods=regions(vals))
        for g in results[lev]['neighborhoods']:
            specs=[read(OUT/'native'/(n+'.json'))['spec'] for n in g['names']]
            assert all(s['hashes']==specs[0]['hashes'] and s['pose']==specs[0]['pose']
                and dict(s['rig'],h=0)==dict(specs[0]['rig'],h=0) for s in specs)
    savecsv(OUT/'working_height.csv',items);savecsv(OUT/'height_cycles.csv',periods)
    put(OUT/'height_windows.json',results)
    return results
if __name__=='__main__':print(save_tables(load_scores()))
