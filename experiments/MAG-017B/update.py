"""Measured parent, immutable proposal, then a separate cold validation."""
from shape import *
from judge import *
from material_change import difference

PROPOSALS=OUT/'prediction'
DECISIONS=OUT/'decisions'
HIST=OUT/'history'
def rec(label):return read(TRIAL/(label+'.json'))
def audit(label):return read(AUD/(label+'.json'))
def track(label):return load(LOC/'tracks'/(label+'.npz'))
def pred_path(name):return PROPOSALS/(name+'.json')
def result_path(name):return DECISIONS/(name+'.json')
def pred(name):
    path=pred_path(name)
    seal=path.with_suffix('.sha256')
    assert filehash(path)==seal.read_text().strip()
    return read(path)

def route(tag):
    """Append-only attempt numbers. A rejection always leaves the last accepted design intact."""
    parent=tag+'0';scale=1.;seq=[]
    for i in range(1,P['max_rounds']+1):
        name=tag+str(i)
        if not result_path(name).exists():break
        row=read(result_path(name));proposal=pred(name)
        assert row['parent']==proposal['parent']==parent and row['name']==name
        assert row['prediction_sha']==filehash(pred_path(name))
        assert row['next_parent']==(name if row['accepted'] else parent)
        parent=row['next_parent'];scale=row['next_scale'];seq.append(row)
    return parent,scale,seq

def combine(parent,a4,a8):
    key=restore(parent)[2]['key']
    assert a4['settings']==a8['settings'] and a4['mesh']==a8['mesh']
    assert a4['end']==.48 and a8['end']==.96
    for r in [a4,a8]:
        assert r['key']==key and r['name']==parent and r['state']=='solved'
        assert r['mode']=='adjoint' and r['dt']==dt_case(parent)
        assert r['measure']['contact_norm']>0 and r['measure']['history_norm']>0
        assert r['trace']['backward_last'][1]==0
        assert audit(r['label'])['valid']
    b4,b8=[track(r['label']) for r in [a4,a8]]
    h4,h8=[load(LOC/'adjoint'/(r['label']+'.npz')) for r in [a4,a8]]
    z=(h8['table']-h4['table'])/4
    dx=(h8['direct']-h4['direct'])/4
    grad=(h8['angle']-h4['angle'])/4
    probe=(h8['probe']-h4['probe'])/4
    np.testing.assert_allclose(grad,probe,rtol=1.e-6,atol=1.e-8)
    assert sha(h8['table'])==a8['measure']['adjoint_sha'] and sha(h4['table'])==a4['measure']['adjoint_sha']
    base=audit(a8['label']);D=base['values'][0]
    Dterm=(a8['measure']['terminal_mm']-a4['measure']['terminal_mm'])/4
    repeat=0.
    if parent[1:]!='0':
        accepted=read(result_path(parent))
        assert accepted['accepted'] and accepted['key']==key
        repeat=abs(accepted['D_trial']-D)
        assert base['ok'] and repeat<.001,('parent repeat',repeat,base['failed'])
    hist=dict(parent=parent,key=key,endpoints=[a4['label'],a8['label']],adjoint_endpoint_D=Dterm,baseline_D=D,
              repeat_D_error=max(abs(Dterm-D),repeat),validation_repeat=repeat,
              max_cm_mm=abs(b8['cm'][:161]-b4['cm']).max(0),max_nm=abs(b8['nm'][:161]-b4['nm']).max(),
              max_load_weight=abs(b8['ratio'][:161]-b4['ratio']).max(),rad_gradient=grad,fd_stress_gradient=probe,
              table_norm=np.linalg.norm(z),direct_norm=np.linalg.norm(dx),history_norm=np.linalg.norm(z-dx),
              norm_by_channel=np.linalg.norm(z,axis=0),table_gradient_sha=sha(z))
    assert hist['repeat_D_error']<.001 and max(hist['max_cm_mm'])<.005 and np.isfinite(z).all()
    return z,dx,grad,hist

def risk(r):
    # A warning selects a smaller step. It does not replace any individual hard gate.
    dx=np.array(r['cycles']);dz=np.array(r['drift']);slip=np.array(r['slip'])
    pair=np.minimum(abs(dz)/.35,slip/.50)
    sustained=max(np.where(dz[1:]*dz[:-1]>0,np.minimum(pair[1:],pair[:-1]),0))
    drop=max(0,r['early_mm']-r['late_mm'])
    fall=min(drop/.08,drop/max(.001,.25*r['early_mm']))
    if dx[-1]<dx[-2]<dx[-3]:
        fall=max(fall,min((dx.max()-dx[-1])/.08,(dx.max()-dx[-1])/max(.001,.3*dx.max())))
    return dict(tilt=r['roll_deg']/12,side=r['peak_side']/2,slide=sustained,decay=fall,
                support=max(abs(r['mean_support']-1),abs(r['balanced_support']-1))/.2,
                airborne=float(r['unloaded']>0),floor=max(0.,-r['minimum_shell_y']/.25))
def step_data(charts,grad,scale):
    area=sum(c.area.sum() for c in charts)
    rms=np.sqrt(sum(c.area@(c.linear**2) for c in charts)/area)
    peak=max(abs(c.linear).max() for c in charts)
    t=min(P['rms_target_mm']/max(rms,1.e-16),P['peak_mm']/max(peak,1.e-16)) if rms>1e-13 else 0.
    # Joint angle block, radial normalization. A null component stays null.
    change=P['angle_limit_deg']*grad/max(1.e-6,abs(grad).max())
    return t*scale,change*scale
def surface_stats(c,new):
    info=c.measure(new)
    gain=difference(new,c.f);loss=difference(c.f,new)
    assert abs((gain[0]-loss[0])-(volume(new)-c.base))<1e-5,(gain,loss)
    info.update(added_mm3=gain[0],lost_mm3=loss[0],grow_center=gain[1:]/max(gain[0],1.e-18),
                shrink_center=loss[1:]/max(loss[0],1.e-18))
    return info

def propose(tag,a4,a8):
    parent,scale,seq=route(tag);i=len(seq)+1;name=tag+str(i)
    assert i<=P['max_rounds'] and parent==a8['name']==a4['name']
    if pred_path(name).exists() and pred_path(name).with_suffix('.sha256').exists():
        row=pred(name)
        assert row['parent']==parent and row['key']==restore(name)[2]['key'] and row['baseline']==a8['label']
        assert row['table']==sha(mesh(name)['tb'])
        return row
    d,a,r=restore(parent);base=audit(a8['label'])
    z,dx,grad,hist=combine(parent,a4,a8)
    raw=pullback(parent,z)
    charts=[Chart(k,f,raw[k]) for k,f in enumerate(a)]
    fields=np.stack([c.g for c in charts])
    hist.update(surface=[c.info for c in charts],field_sha=[sha(u) for u in fields])
    dest=HIST/(parent+'.json')
    if dest.exists():assert digest(read(dest))==digest(hist)
    else:
        pack(LOC/'gradient'/(parent+'.npz'),raw=raw,fields=fields,angle=grad,table=z,direct=dx)
        # Quantitative light samples of the actual normal gradient. Full local arrays are hashed.
        for c in charts:
            ix=np.arange(0,len(c.p),5)
            pack(OUT/'surface'/(parent+'_'+str(c.k)+'.npz'),points=c.p[ix].astype('f4'),
                 step=c.linear[ix],gradient=interp(c.g,iw=c.iw)[ix],weights=c.area[ix])
        put(dest,hist)
    margin=risk(base)
    warnings=[k for k,v in margin.items() if v>=.75]
    recovery=not base['ok']
    assert parent[1:]=='0' or not recovery
    if warnings or recovery:scale=min(P['risk_scale'],scale)
    attempts=[]
    for j in range(8):
        t,degrees=step_data(charts,grad,scale)
        v=[c.repair(t) for c in charts];new=np.stack([x[0] for x in v])
        theta=(np.array(d['angles'])+degrees+180)%360-180
        angles=(theta-np.array(d['angles'])+180)%360-180
        assert max(abs(angles))<=P['angle_limit_deg']+1e-8
        pose=dict(d,angles=theta.tolist(),parent=parent)
        pose.pop('symmetric',None)
        geo=inspect(pose,new);fail=[]
        if not geo['ok']:fail.append(geo['reason'])
        peak=max(abs(surface_displacement(c.f,new[k],c.p)).max() for k,c in enumerate(charts))
        parts=np.array([inner(c.g,new[k]-c.f) for k,c in enumerate(charts)])
        terms=np.r_[parts,grad*np.deg2rad(angles)]
        if sum(terms)<=1.e-12:fail.append('no resolved ascent')
        if not fail:
            stats=[dict(**surface_stats(c,new[k]),**v[k][1]) for k,c in enumerate(charts)]
            peak=max(s['peak'] for s in stats)
        if peak>P['peak_mm']+1.e-7:fail.append('peak after repair')
        if not fail:
            try:build(parent,probe=new)
            except AssertionError:fail.append('mask/mass')
        attempts.append(dict(scale=scale,t=t,peak=peak,fail=fail))
        if not fail:break
        scale*=min(.68,.9*P['peak_mm']/max(peak,1.e-15))
    else:
        put(OUT/'blocked'/(name+'_repair.json'),attempts)
        raise ValueError('no feasible repaired proposal '+name+' '+str(fail))
    np.testing.assert_allclose(geo['cores'],r['geometry']['cores'],atol=2e-6,rtol=0)
    assert abs(geo['gel']-r['geometry']['gel'])<6e-6 and geo['lead'] and geo['cover_min_field']>=-1.e-6
    item=save(name,pose,new,geo,parent=parent,parent_key=r['key'],seed=tag,source='joint native adjoint')
    info=build(name);g0=mesh(parent);m=mesh(name)
    for k in ['x','e','ids','rho','axis']:np.testing.assert_array_equal(g0[k],m[k])
    np.testing.assert_array_equal(g0['tb'][:,9],m['tb'][:,9])
    delta=m['tb'][:,:9]-g0['tb'][:,:9]
    tab=inner(z,delta)
    errors=dict(minimum=.003,repeat=5*hist['repeat_D_error'],mapping=2*abs(sum(parts)-tab),roundoff=1.e-6)
    entry=dict(name=name,parent=parent,attempt=i,seed=tag,baseline=a8['label'],key=item['key'],parent_key=r['key'],
        gradient_sha=filehash(dest),table=info['table'],mesh=info['mesh'],parent_angles=d['angles'],angles=theta,
        delta_deg=angles,rad_gradient=grad,parts=stats,terms_mm=terms,shape_mm=sum(parts),angle_mm=sum(terms[3:]),
        predicted_mm=sum(terms),table_mm=tab,direct_mm=inner(dx,delta),risk=margin,warnings=warnings,recovery=recovery,
        scale=scale,repairs=attempts,error_mm=errors,resolution_mm=max(errors.values()),D_parent=base['values'][0],
        saved=now(),patch_sha=filehash(OUT/'patches'/(name+'.npz')))
    path=pred_path(name);put(path,entry);write(path.with_suffix('.sha256'),filehash(path)+'\n')
    log('sealed',name,parent,angles,terms,'floor',entry['resolution_mm'])
    return pred(name)

def decide(name,validation):
    row=pred(name);parent=row['parent'];label=validation['label']
    assert validation['name']==name and row['key']==validation['key'] and row['mesh']==validation['mesh']
    assert row['table']==validation['table'] and validation['mode']=='forward'
    assert validation['settings']==rec(row['baseline'])['settings']
    assert row['saved']<=validation['start']
    if result_path(name).exists():return read(result_path(name))
    val=audit(label) if validation['state']=='solved' else None
    trial_risk=risk(val) if val else None
    gain=val['values'][0]-row['D_parent'] if val else None
    recovery=row['recovery'];is_num=not val or not val['valid'] or len(validation['trace']['retimed'])>0
    reject=[k for k in row['warnings'] if trial_risk and trial_risk[k]>row['risk'][k]+1.e-6]
    accept=False
    if is_num:reason='numerical'
    elif not val['ok']:reason='failed_motion'
    elif reject:reason='worse_near_boundary'
    elif recovery:accept=True;reason='first_stable'
    elif abs(gain)<=row['resolution_mm']:reason='unresolved'
    elif gain<0:reason='decreased'
    else:accept=True;reason='resolved_gain'
    # The first stable member has no qualified speed comparator.
    rate=gain/row['predicted_mm'] if gain is not None and not recovery and not is_num else None
    next_scale=min(1.,row['scale']*1.3) if accept else P['retry_scale']*row['scale']
    time_used=[q for q in ledger()['items'] if q['name']==name]
    result=dict(name=name,parent=parent,attempt=row['attempt'],baseline=row['baseline'],validation=label,
        key=row['key'],parent_key=row['parent_key'],prediction_sha=filehash(pred_path(name)),accepted=accept,
        reason=reason,recovery=recovery,numerical=is_num,risk_regressions=reject,issues=(val or {}).get('failed',[]),
        D_parent=row['D_parent'],D_trial=val['values'][0] if val else None,raw_difference=gain,
        speed_gain=gain if accept and not recovery else None,predicted=row['predicted_mm'],measured_over_predicted=rate,
        threshold=row['resolution_mm'],validation_risk=trial_risk,next_scale=next_scale,next_parent=name if accept else parent,
        validation_s=sum(q.get('seconds',0) for q in time_used),evaluated=now())
    put(result_path(name),result);log('decision',name,reason,gain,'next',result['next_parent'])
    return read(result_path(name))

def shape_only(proposal):
    name=proposal['name'];control=name+'s';parent=proposal['parent']
    pose,a,item=restore(name)
    assert item['key']==proposal['key']
    d=dict(pose,angles=proposal['parent_angles'])
    if not (OUT/'design'/(control+'.json')).exists():
        save(control,d,a,item['geometry'],parent=name,counterfactual_parent=parent,seed=name[0],source='new shape with unchanged angles')
    assert [sha(v) for v in a]==restore(control)[2]['hashes']
    build(control)
    np.testing.assert_array_equal(mesh(control)['tb'],mesh(name)['tb'])
    np.testing.assert_array_equal(mesh(control)['M'],mesh(parent)['M'])
    return control
