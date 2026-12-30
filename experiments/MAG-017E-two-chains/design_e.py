"""Create a one-use, physically verified 017E design from an audited parent."""
from paths_e import *
from basis_e import m, difference, area_samples, surface_displacement, remap
from build import geometry, validate_lattice
from motion_screen import _markers
from metrics_e import metrics
from timing import rig_id
from stability import policy_id
import shutil, re
def make_key(pose,a):
    return m.digest([m.S,[m.sha(f) for f in a],pose])
def compare_fields(before,after):
    changes=[]
    for i,(f,b) in enumerate(zip(before,after)):
        if np.array_equal(f,b):
            changes.append(dict(k=i,rms=0.,peak=0.,added=0.,removed=0.,gain_center=None,loss_center=None))
            continue
        a=difference(b,f);v=difference(f,b)
        assert abs(a[0]-v[0])<1.e-5,(a,v)
        p,w=area_samples(f);q,y=area_samples(b)
        dn=surface_displacement(f,b,p);prev=surface_displacement(b,f,q)
        changes.append(dict(k=i,rms=float(np.sqrt((w@(dn**2)+y@(prev**2))/(y.sum()+w.sum()))),
              peak=max(abs(dn).max(),abs(prev).max()),added=a[0],removed=v[0],
              gain_center=a[1:]/a[0] if a[0]>1.e-10 else None,
              loss_center=v[1:]/v[0] if v[0]>1.e-10 else None,
              max_growth=p[dn.argmax()],growth_mm=max(dn),max_retreat=p[dn.argmin()],retreat_mm=min(dn)))
    return changes
def from_exact(parent,shape_name,angle_name):
    d,a,r=m.restore(parent)
    _,fields,_=m.restore(shape_name)
    other,_,_=m.restore(angle_name)
    assert shape_name[0]==angle_name[0]==parent[0]
    pose=dict(d,angles=other['angles'])
    geo=m.inspect(pose,fields)
    assert geo['ok']
    parts=compare_fields(a,fields)
    x=np.r_[[z['rms']/.01 for z in parts],(np.array(pose['angles'])-d['angles'])/.2]
    return dict(pose=pose,fields=fields,geo=geo,parts=parts,x=x,scale=1.,
                radius=None,r=float(np.linalg.norm(x)),log=[],table=remap(parent,fields))
def register(name,parent,corrected,role,chain,record):
    assert re.fullmatch('[BCDNGRH]_[PS]_[0-9]{3}',name) and name[0]==parent[0] and name[2]==chain
    assert role in {'probe','check','repeat','trial','cross','advance_control'}
    assert metrics(parent)['route']!='HOLD'
    dest=S/'plans'/(name+'.json')
    assert not dest.exists() and not (JOBS/name).exists()
    p0,a0,r0=m.restore(parent)
    a=corrected['fields'];d=corrected['pose']
    seed=name[0]+'0';ds,_,sr=m.restore(seed)
    key=make_key(d,a)
    assert key not in [x['key'] for x in load_json(D/'local/prepared/inputs.json')['cases'].values()]
    matches=[p.stem for p in (S/'plans').glob('*.json') if key==load_json(p)['key']]
    if role=='repeat':
        assert matches==[record['reference']] and len(matches[0])>2
        assert load_json(get_run(matches[0])/'status.json')['state']=='AUDITED'
    else:assert not matches,('reuse, no new job',matches)
    assert d['Q']==p0['Q']==ds['Q'] and d['tilt_deg']==p0['tilt_deg']==ds['tilt_deg']
    geo=m.inspect(d,a);assert geo['ok'] and corrected['geo']['ok']
    assert abs(geo['gel']-sr['geometry']['gel'])<1e-5
    np.testing.assert_allclose(geo['cores'],sr['geometry']['cores'],rtol=0,atol=3.e-6)
    np.testing.assert_array_equal(a[0,:,m.Y<=m.BASE],a0[0,:,m.Y<=m.BASE])
    stats=compare_fields(a0,a)
    angle=np.array(d['angles'])-p0['angles']
    rad=float(np.linalg.norm(np.r_[[e['rms']/.01 for e in stats],np.deg2rad(angle)/np.deg2rad(.2)]))
    assert abs(rad-corrected['r'])<1e-6
    if role not in ('cross','repeat'):
        cap=2.;turn_limit=2.
        if record.get('protocol_change'):
            change=S/'redirect.json'
            assert record['protocol_change']==sha_file(change)
            updated=load_json(change)
            assert (seed,chain) in [('H0','P'),('C0','S')]
            cap=updated[chain]['max_radius'];turn_limit=updated[chain]['angle_cap_deg']
        assert rad<=corrected['radius']+1.e-8 and corrected['radius']<=cap
        assert max(i['peak'] for i in stats)<=.13 and abs(angle).max()<=turn_limit
    dst=WORK/'study/design'/(name+'.json')
    if not dst.exists():m.save(name,d,a,geo,parent=parent)
    assert m.restore(name)[2]['key']==key
    imp=m.build(name,freeze=False);g=m.mesh(name)
    g['battery_markers_mm'],g['pcb_markers_mm']=[x[::13] for x in m.surfaces(d)]
    g['shell_markers_mm']=m.edge(a[0]);g['static_ok']=np.asarray(geo['ok'])
    with np.load(D/'local/prepared'/seed/'input.npz',allow_pickle=False) as original:
        for k in ['x','e','ids','axis','rho','battery_markers_mm','pcb_markers_mm']:
            np.testing.assert_array_equal(g[k],original[k])
        np.testing.assert_array_equal(g['gauss'][:,:,9],original['gauss'][:,:,9])
    for qk in ('battery_markers_mm','pcb_markers_mm','shell_markers_mm'):
        q=g[qk]
        np.testing.assert_allclose(_markers(g,q,np.zeros((1,len(g['x']),3)))(0,1)[0],q+[0.,1.2,0.],atol=1e-9,rtol=0)
    assert imp['table']==m.sha(corrected['table'])==m.sha(g['tb']) and imp['key']==key
    assert imp['mesh']==sha_file(m.lattice(parent))
    assert imp['angles_deg']==d['angles']
    if role=='repeat':assert imp['table']==metrics(record['reference'])['sha_table']
    validate_lattice(g)
    mesh=L/'inputs'/(name+'.npz');m.pack(mesh,**g)
    for folder,ext in [('design','json'),('imports','json'),('patches','npz')]:
        rel=Path(folder)/(name+'.'+ext)
        (S/folder).mkdir(parents=True,exist_ok=True)
        shutil.copyfile(WORK/'study'/rel,S/rel)
    table_path=S/'imports'/(name+'.json')
    _,v=geometry(mesh,table_path)
    assert v['key']==key and v['table']==m.sha(g['tb'])
    data=dict(name=name,parent=parent,parent_key=r0['key'],parent_log_sha=metrics(parent)['log_sha'],
         created=now(),time_epoch=time.time(),role=role,chain=chain,key=key,fixture_id=rig_id(),policy_id=policy_id(),
         design_sha=sha_file(S/'design'/(name+'.json')),patch_sha=sha_file(S/'patches'/(name+'.npz')),
         import_sha=sha_file(table_path),mesh_sha=sha_file(mesh),lattice=imp['mesh'],table=imp['table'],
         angles_deg=d['angles'],angle_change_deg=angle,coords=corrected['x'],radius=corrected['radius'],actual_radius=rad,
         volume_mm3=geo['cores'],gel_mm3=geo['gel'],min_gap_mm=geo['min_gap'],static_progress=corrected['log'],
         changes=stats,analysis=record)
    dump(dest,data,unique=True)
    print('Registered',name,role,'R',rad,'table',data['table'][:10],'key',key[:10],flush=True)
    return data
