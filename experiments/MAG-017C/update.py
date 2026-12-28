"""Measured parent, immutable proposal, then a separate cold validation."""
from shape import *
from trust import allocate,radius,T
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

def risk(r):
    # Drop is evaluated only on the settled four positive cycles.
    dx=np.array(r['cycles'][2:]);dz=np.array(r['drift']);slip=np.array(r['slip'])
    pair=np.minimum(abs(dz)/.35,slip/.50)
    sustained=max(np.where(dz[1:]*dz[:-1]>0,np.minimum(pair[1:],pair[:-1]),0))
    drop=max(0,r['early_mm']-r['late_mm'])
    fall=min(drop/.08,drop/max(.001,.25*r['early_mm']))
    if dx[-1]<dx[-2]<dx[-3]:
        fall=max(fall,min((dx.max()-dx[-1])/.08,(dx.max()-dx[-1])/max(.001,.3*dx.max())))
    return dict(tilt=r['roll_deg']/12,side=r['peak_side']/2,slide=sustained,decay=fall,
                support=max(abs(r['mean_support']-1),abs(r['balanced_support']-1))/.2,
                airborne=float(r['unloaded']>0),floor=max(0.,-r['minimum_shell_y']/.25))
def surface_stats(c,new):
    info=c.measure(new)
    gain=difference(new,c.f);loss=difference(c.f,new)
    assert abs((gain[0]-loss[0])-(volume(new)-c.base))<1e-5,(gain,loss)
    info.update(added_mm3=gain[0],lost_mm3=loss[0],grow_center=gain[1:]/max(gain[0],1.e-18),
                shrink_center=loss[1:]/max(loss[0],1.e-18))
    return info

def evidence(label):return load(OUT/'evidence'/(label+'.npz'))
def combine(a2,a8,repeat_labels):
    assert a2['end']==.24 and a8['end']==.96 and repeat_labels
    assert a2['settings']==a8['settings'] and a2['mesh']==a8['mesh']
    key=restore('B1')[2]['key']
    for a in [a2,a8]:
        assert a['name']=='B1' and a['key']==key and a['state']=='solved'
        assert a['mode']=='adjoint' and a['dt']==.001 and a['trace']['uniform']
        assert a['measure']['contact_norm']>0 and a['measure']['history_norm']>0
        assert a['trace']['backward_last'][1]==0 and audit(a['label'])['ok']
    b2,b8=[track(v['label']) for v in [a2,a8]]
    h2,h8=[load(LOC/'adjoint'/(v['label']+'.npz')) for v in [a2,a8]]
    for q,v in [(h2,a2),(h8,a8)]:assert sha(q['table'])==v['measure']['adjoint_sha']
    assert abs(h2['angle']).max()<1.e-8 and np.linalg.norm(h8['angle'])>1.e-10
    z,dx,grad,probe=[(h8[k]-h2[k])/6 for k in ['table','direct','angle','probe']]
    np.testing.assert_allclose(grad,probe,rtol=1e-6,atol=1e-8)
    D=audit(a8['label'])['D6']
    Dterm=(a8['measure']['terminal_mm']-a2['measure']['terminal_mm'])/6
    scores={};errs={};cmerr={}
    assert a8['label'] in repeat_labels and any(rec(i)['mode']=='forward' for i in repeat_labels)
    for i in repeat_labels:
        r=rec(i)
        assert r['name']=='B1' and r['end']==.96 and r['key']==key and audit(i)['ok'] and r['settings']==a8['settings']
        scores[i]=audit(i)['D6']
        errs[i]=abs(scores[i]-D)
        cmerr[i]=np.max(abs(evidence(i)['cm']-b8['cm']))
    repeat=max(scores.values())-min(scores.values())
    hist=dict(parent='B1',key=key,endpoints=[a2['label'],a8['label']],adjoint_endpoint_D=Dterm,baseline_D=D,
              repeat_D_error=repeat,measured_scores=scores,repeat_errors=errs,cm_errors=cmerr,
              max_cm_mm=abs(b8['cm'][:81]-b2['cm']).max(0),max_nm=abs(b8['nm'][:81]-b2['nm']).max(),
              max_load_weight=abs(b8['ratio'][:81]-b2['ratio']).max(),rad_gradient=grad,fd_stress_gradient=probe,
              table_norm=np.linalg.norm(z),direct_norm=np.linalg.norm(dx),history_norm=np.linalg.norm(z-dx),
              norm_by_channel=np.linalg.norm(z,axis=0),table_gradient_sha=sha(z))
    assert abs(Dterm-D)<.001 and repeat<.001 and max(cmerr.values())<.005 and max(hist['max_cm_mm'])<.005
    assert np.isfinite(z).all() and np.isfinite(grad).all()
    return z,dx,grad,hist

def directions(charts,grad,delta):
    gains=np.zeros(5);units=np.zeros(3);signs=np.zeros(2)
    for k,c in enumerate(charts):
        assert np.isfinite([c.speed,c.info['ascent']]).all()
        if c.speed<=1.e-13 or c.info['ascent']<=0:continue
        factor=T['rms']/c.speed
        slope=inner(c.g,c.step*factor)
        assert np.isfinite(slope) and slope>=-1e-12
        if slope>1.e-10:gains[k]=slope;units[k]=factor
    for k,g in enumerate(grad):
        c=abs(g)*np.deg2rad(T['deg'])
        if c>1.e-10:gains[k+3]=c;signs[k]=np.sign(g)
    coeff=allocate(gains,delta)
    return gains,coeff,units,signs

def static(charts,grad,d,old,scale,coeff,units,signs,delta):
    t=scale*coeff[:3]*units
    degrees=scale*coeff[3:]*signs*T['deg']
    v=[c.repair(f) for c,f in zip(charts,t)]
    new=np.stack([a[0] for a in v])
    theta=np.asarray(d['angles'])+degrees
    angles=theta-d['angles']
    pose=dict(d,angles=theta.tolist(),parent='B1')
    geo=inspect(pose,new)
    stats=[dict(**surface_stats(c,new[k]),**v[k][1]) for k,c in enumerate(charts)]
    peak=max(z['peak'] for z in stats)
    rms=np.array([z['rms'] for z in stats])
    actual=np.r_[rms/T['rms'],abs(angles)/T['deg']]
    r=np.linalg.norm(actual)
    parts=np.array([inner(c.g,new[k]-c.f) for k,c in enumerate(charts)])
    terms=np.r_[parts,grad*np.deg2rad(angles)]
    assert np.isfinite(np.r_[r,terms,peak]).all()
    fail=[]
    if not geo['ok']:fail.append(geo['reason'])
    if peak>P['peak_mm']:fail.append('peak')
    if abs(angles).max()>P['angle_limit_deg']:fail.append('angle')
    if r>delta:fail.append('radius')
    if min(terms)<-1.e-8:fail.append('direction')
    if not fail:
        try:build('B1',probe=new)
        except AssertionError:fail.append('mask/mass')
    check=dict(scale=scale,peak=peak,r=r,fail=fail,actual=actual,terms=terms)
    return new,pose,geo,stats,check

def propose(a2,a8,repeat_labels):
    name='B2';parent='B1';delta=T['delta']
    if pred_path(name).exists():
        entry=pred(name)
        assert entry['baseline']==a8['label'] and entry['parent']==parent and entry['key']==restore(name)[2]['key']
        assert entry['table']==sha(mesh(name)['tb'])
        return entry
    d,a,r=restore(parent);base=audit(a8['label'])
    z,dx,grad,hist=combine(a2,a8,repeat_labels)
    raw=pullback(parent,z);charts=[Chart(k,f,raw[k]) for k,f in enumerate(a)]
    fields=np.stack([c.g for c in charts])
    hist.update(surface=[c.info for c in charts],field_sha=[sha(u) for u in fields])
    dest=HIST/'B1.json'
    pack(LOC/'gradient/B1.npz',raw=raw,fields=fields,angle=grad,table=z,direct=dx)
    put(dest,hist)
    margin=risk(base);warnings=[k for k,v in margin.items() if v>=T['risk']]
    gains,coeff,units,signs=directions(charts,grad,delta)
    if not gains.any():
        put(OUT/'no_ascent.json',dict(reason='no reliable direction',gains=gains,baseline=a8['label']))
        return None
    scale=.5 if warnings else 1.
    attempts=[]
    for i in range(2):
        new,pose,geo,stats,check=static(charts,grad,d,r,scale,coeff,units,signs,delta)
        attempts.append(check)
        put(OUT/'static/repair.json',attempts)
        if not check['fail']:break
        if 'direction' in check['fail']:raise ValueError('projection sign')
        # One repair only, informed by measured normal extent, radius or a hard static constraint.
        scale*=min(.995*delta/max(check['r'],1.e-15),.975*P['peak_mm']/max(check['peak'],1.e-15),
                   .5 if set(check['fail'])-{'peak','radius'} else .995)
    else:raise ValueError('static repair failed')
    np.testing.assert_allclose(geo['cores'],r['geometry']['cores'],atol=2e-6,rtol=0)
    assert abs(geo['gel']-r['geometry']['gel'])<6e-6 and geo['lead'] and geo['cover_min_field']>=-1.e-6
    item=save(name,pose,new,geo,parent=parent,parent_key=r['key'],source='D6 joint native adjoint')
    info=build(name);g0=mesh(parent);m=mesh(name)
    for k in ['x','e','ids','rho','axis']:np.testing.assert_array_equal(g0[k],m[k])
    np.testing.assert_array_equal(g0['tb'][:,9],m['tb'][:,9])
    shift=m['tb'][:,:9]-g0['tb'][:,:9]
    tab=inner(z,shift);terms=check['terms'];em=abs(sum(terms[:3])-tab)
    eps=max(T['min_gain'],5*hist['repeat_D_error'],2*em)
    angles=np.array(pose['angles'])-d['angles']
    actual=np.r_[[p['rms'] for p in stats],angles]
    plan=coeff*np.r_[[T['rms']]*3,T['deg']*signs]
    rows=[]
    for k,part in enumerate(['外壳','芯 1','芯 2','芯 1 角','芯 2 角']):
        direction=('生长与收缩' if k<3 else ('正转' if signs[k-3]>0 else '负转')) if coeff[k]>0 else '不变'
        rows.append(dict(part=part,direction=direction,c=gains[k],a=coeff[k],plan=plan[k],pre=plan[k]*scale,
                         repaired=actual[k],units='mm RMS' if k<3 else 'deg',predicted=terms[k]))
    entry=dict(name=name,parent=parent,baseline=a8['label'],key=item['key'],parent_key=r['key'],gradient_sha=filehash(dest),
               table=info['table'],mesh=info['mesh'],parent_angles=d['angles'],angles=pose['angles'],delta_deg=angles,
               rad_gradient=grad,parts=stats,terms_mm=terms,shape_mm=sum(terms[:3]),angle_mm=sum(terms[3:]),P=sum(terms),
               table_mm=tab,direct_mm=inner(dx,shift),risk=margin,warnings=warnings,scale=scale,repairs=attempts,
               e_repeat=hist['repeat_D_error'],e_map=em,eps=eps,D_parent=base['D6'],S_parent=base['S6'],
               delta=delta,r=check['r'],allocation=rows,first_order_unrepaired=coeff@gains,validate=sum(terms)>eps,
               saved=now(),sealed_epoch=time.time(),patch_sha=filehash(OUT/'patches/B2.npz'))
    path=pred_path(name);table('allocation',rows);put(path,entry)
    write(path.with_suffix('.sha256'),filehash(path)+'\n')
    log('sealed B2',terms,check['r'],eps)
    return pred(name)

def decide(label):
    row=pred('B2');r=rec(label);v=audit(label)
    assert row['validate'] and row['sealed_epoch']<r['epoch'] and r['name']=='B2'
    assert r['key']==row['key'] and r['mesh']==row['mesh'] and r['table']==row['table']
    assert r['mode']=='forward' and r['state']=='solved' and r['trace']['uniform'] and v['valid']
    assert r['settings']==rec(row['baseline'])['settings']
    rv=risk(v);warn=[k for k,x in rv.items() if x>=T['risk']]
    regression=[k for k in row['warnings'] if rv[k]>row['risk'][k]+1e-6]
    feasible=v['ok'] and not regression and restore('B2')[2]['geometry']['ok']
    gain=v['D6']-row['D_parent']
    d=radius(row['P'],gain,row['eps'],row['r'],row['delta'],feasible,bool(warn or row['warnings']))
    d.update(validation=label,baseline=row['baseline'],prediction_sha=filehash(pred_path('B2')),key=r['key'],
             A=gain,P=row['P'],eps=row['eps'],D6=v['D6'],S6=v['S6'],risk=rv,risk_flags=warn,regressions=regression,
             failed=v['failed'],kept='B2' if d['accepted'] else 'B1',at=now(),epoch=time.time())
    put(result_path('B2'),d)
    if d['reason']=='reversal':
        # Check units, signs of the post-repair dot products and contact changes before any decision to retry.
        b=audit(row['baseline']);p=evidence(row['baseline']);s=evidence(label)
        a0=restore('B1')[1];a1=restore('B2')[1]
        w=load(LOC/'gradient/B1.npz')
        cross=np.r_[[np.sum(g*(y-x)) for g,y,x in zip(w['fields'],a1,a0)],w['angle']*np.deg2rad(row['delta_deg'])]
        np.testing.assert_allclose(cross,row['terms_mm'],atol=1e-11)
        def switches(q):return np.flatnonzero(np.diff((q['ratio'][80:]>.01).astype(int)))+81
        put(OUT/'reversal.json',dict(shape_angle_recheck=cross,unit='mm/T using radians',contact_frames=[switches(p),switches(s)],
            load_peak_change=max(abs(s['ratio'][80:]-p['ratio'][80:])),floor_peak_change_mm=max(abs(s['floor'][80:]-p['floor'][80:])),
            per_cycle=np.array(v['cycles'])-b['cycles'],phase=np.array(v['quarters_mm'])-b['quarters_mm'],
            conclusion='已复核六圈梯度、弧度和接触时序。没有已确认且可针对修正的实现错误，保留 B1，停止更新。'))
    return d

def decompose(label):
    q=read(result_path('B2'));s=audit(label);row=pred('B2')
    assert q['accepted'] and s['ok'] and rec(label)['name']=='B2s'
    assert restore('B2s')[2]['hashes']==restore('B2')[2]['hashes'] and rec(label)['table']==row['table']
    assert rec(label)['M']==rec(row['baseline'])['M'] and rec(label)['settings']==rec(row['baseline'])['settings']
    a=s['D6']-row['D_parent'];b=q['D6']-s['D6']
    assert abs(a+b-q['A'])<1.e-10
    put(OUT/'control.json',dict(labels=[row['baseline'],label,q['validation']],S6=[row['S_parent'],s['S6'],q['S6']],
        D6=[row['D_parent'],s['D6'],q['D6']],shape=a,angle_at_new_shape=b))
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
