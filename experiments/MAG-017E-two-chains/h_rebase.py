"""New P lineage only. Bigger, opt-in steps after the G0 paired response was examined."""
from propose_e import *
from model_e import *
from h_direction import joint,estimate
from endpoint_e import count,cap
from screen_monitor import exclusive
def change():
    return sha_file(S/'redirect.json')
def reserve():
    assert not (S/'redirect.json').exists() and count()==15
    assert get_line('P')['parent']=='G_P_008' and get_line('P')['accepted']==['G_P_008']
    assert not list((S/'plans').glob('H_*.json'))
    v=metrics('H0');assert v['route']=='PERFORMANCE_ONLY' and v['active']==['net']
    assert v['key']==m.restore('H0')[2]['key']
    raw,cues=estimate()
    rec=dict(at=now(),before_new_H0='no H0 update started',new_instruction='换一个更好的构型，增大改变的步长，要在几轮改变中确实看到效果',
        original_budget=sha_file(S/'budget.json'),used=count(),remaining=cap()['max_launches']-count(),
        P=dict(old='G0',old_last='G_P_008',new='H0',S6_mm=v['S6_mm'],focus='net',window_ms=[1125,1162],
            rationale='Three positive phase segments, one concentrated negative phase, no earlier qualification.',
            local_limit_mm=.13,initial_radius=90.,max_radius=180.,angle_cap_deg=36.,probe_fraction=.5,
            ray_sha=sha_file(S/'directions/H0_joint.json'),model='one signed joint ray, latest complete measured secant',
            validation='compare full six turns from same parent; after each measured acceptance refresh the directional slope'),
        S=dict(new='C0',focus='impact_peak',initial_radius=8.,max_radius=12.,angle_cap_deg=2.,
            condition='require successful original half-step, ascent of S6 and lower continuous and raw peak'),
        repeat_references=['G_P_006','C_S_006'],repeat_transport='proxy only, no assertion of zero H-line repeat error',
        shape_unit_mm=.010,angle_unit_deg=.20,normal_blur_mm=2.,gates_unchanged=True,
        available=dict(H_joint_measurement=1,H_trials=3,S_trials=1,S_drive_control=1,P_cross=2,flexible=1))
    assert sum(rec['available'].values())==rec['remaining']
    dump(S/'redirect.json',rec,True)
    part=joint('H0',.5,45.)
    return register('H_P_001','H0',part,'probe','P',dict(axis='joint',direction=cues['initial_x'],
         normalization='original units',proposal_scale=.5,protocol_change=change(),
         before_physical_solve=True,used_as_training_only=True,root_net=v['S6_mm']))
def handover():
    # The old controller must have exited after 15 E reservations.
    assert count()==15 and (S/'plans/H_P_001.json').exists()
    assert load_json(S/'redirect.json')['original_budget']==sha_file(S/'budget.json')
    old=get_line('P');s=get_line('S')
    assert old['root']=='G0' and old['parent']=='G_P_008' and s['root']=='C0'
    assert s['check'] and s['check']['valid'] and not s['pause']
    assert not old['pause'] and not s['trials']
    path=chain_file('P_G0')
    if not path.exists():
        old.update(finished=True,reason='lineage switched after user requested a larger joint response')
        dump(path,old,True)
    h=initial('P','H0')
    reps=[np.array(x['repeat']['abs_delta']) for x in (old,s)]
    # H0 does not have a repeat yet. Use a positive resolution floor above the
    # observed two same-workflow repeats, including on the scalar repair scale.
    e=np.maximum(np.maximum(*reps),1.e-6)
    h.update(chosen=now(),protocol_change=change(),goal='H0_joint',
         repeat=dict(reference='G_P_001 and C_S_001',confirmation='G_P_006 and C_S_006',
                 exact_route=old['repeat']['exact_route'] and s['repeat']['exact_route'],
                 abs_delta=e,max_abs_D=e[0],scope='conservative transferred floor, not an H0 measurement'),
         radius=90.,max_radius=180.,probe_axes=[],root_source='independent H0')
    s.update(radius=8.,max_radius=12.,protocol_change=change())
    dump(chain_file('P'),h)
    dump(chain_file('S'),s)
    print('handover',h['root'],h['radius'],s['root'],s['radius'])
def h_model(line):
    # A genuine physical pair fixes a slope along exactly one signed ray.
    name=line['accepted'][-1] if line['accepted'] else line['probes'][0]
    p=plan_for(name);prev=metrics(p['parent']);cur=metrics(name)
    assert p['name']==name and p['analysis']['protocol_change']==change()
    assert prev['route']!='HOLD' and cur['route']!='HOLD'
    refvec=np.asarray(load_json(S/'directions/H0_joint.json')['initial_x'])/90
    sign=np.sign(np.dot(refvec,p['coords']));assert sign
    delta=sign*p['actual_radius']
    shift=values(cur)-values(prev)
    diff=get_table(name)-get_table(prev['name'])
    assert np.linalg.norm(diff)>1.e-9
    return dict(observations=[prev['name'],cur['name']],x=np.array(p['coords']),sign=sign,norm=delta,
                G=(shift/delta)[:,None],anchor=refvec,table=diff)
def project(h,b,c):
    # Least squares for the material table; angles use actual radians. Also
    # compare prediction using the measured surface coordinates directly.
    vec=h['x'];x=np.asarray(c['x']);s=h['norm']
    ratio=float(vec@x/(vec@vec))
    db=(c['table'][:,:9]-get_table(b['name']))
    dt=h['table']
    mratio=float((dt*db).sum()/np.sum(dt**2))
    mfrac=np.linalg.norm(db-mratio*dt)/max(np.linalg.norm(db),1.e-12)
    angle0=np.deg2rad(vec[3:]*.2)/np.deg2rad(.20)
    angle=np.deg2rad(x[3:]*.2)/np.deg2rad(.20)
    q=(mratio*(vec[:3]@vec[:3])+angle@angle0)/(vec@vec)
    return float(q*s),float(ratio*s),float(mfrac),float(mratio)
def h_offer(line,manual_fraction=None):
    key=line['parent'];parent=metrics(key)
    assert line['chain']=='P' and line['root']=='H0' and line['protocol_change']==change()
    h=h_model(line);G=h['G'];r=line['radius'];mode=domain(parent,line)
    g,H,c=limits(parent,line,h)
    d=propose(g*r,H*r,c,1.)
    if d['status']!='proposal':return None,dict(solver=d,reason='no feasible improving ray')
    scalar=float(d['step'][0])*r
    if manual_fraction is not None:scalar*=manual_fraction
    seed=values(parent);ind=scale(parent,line);start=objective(seed,mode,ind)
    repeat=ready_repeat(line);noise=repeat['abs_delta']
    er=noise[0] if mode=='advance' else max(noise[1+K:][i] for i in ind)
    check=dict(parent=key,solver=d,mode=mode,raw=parent['raw'],observations=h['observations'],
               focus_ms=dict(roll=parent['roll_at'],peak=parent['peak_ms'],rise=parent['rise_end_ms'],
                             worst_cycle=1+int(np.argmin(parent['dx']))),adjustments=[])
    for shrink in (1.,.8,.60,.40):
        step=scalar*shrink
        corr=joint(key,step/90,r)
        t,u,miss,mt=project(h,parent,corr)
        new=seed+G[:,0]*t
        other=seed+G[:,0]*u
        val=objective(new,mode,ind)
        pred=val-start
        drop=raw_obj(new,mode,ind)-raw_obj(seed,mode,ind)
        maperr=abs(objective(other,mode,ind)-val)
        ep=abs(other[0]-new[0])
        eps=max(.003 if mode=='advance' else 1e-5,5*er,2*maperr)
        eps_d=max(.003,5*noise[0],2*ep)
        guards=c+H[:,0]*t-np.maximum(c,0.)
        protected=bool(np.max(guards,initial=0.)<=1.e-7)
        x=dict(fraction=shrink,R=corr['r'],predicted=pred,forecast_dD=new[0]-parent['D'],map=miss,
               guards=protected,eps=eps,angle_change_deg=corr['x'][3:]*.2,projection=t)
        check['adjustments'].append(x)
        if make_key(corr['pose'],corr['fields']) in codes():continue
        if pred<=eps or drop<=0. or not protected or miss>.35:continue
        if new[0]-parent['D']<=eps_d:continue
        data=dict(**check,protocol_change=change(),direction=h['anchor'],slope=G[:,0],map_table_scale=mt,
              slope_order=['D']+KEYS+['soft_'+k for k in KEYS],index=ind,targets=[KEYS[i] for i in ind],focus='net',
              direction_scale=step/90,geometric=[u],projected=[t],unrepresented_table_fraction=miss,
              predicted_D=new[0],predicted_S6=6*new[0],predicted_delta_D=new[0]-parent['D'],
              signed_guard_residual=guards,protected=protected,prediction=pred,predicted_raw_drop=drop,
              current_scalar=start,map_error=maperr,map_error_D=ep,prediction_vector=new,repeat_error=er,
              eps=eps,epsilon_D=eps_d,repeat_case=repeat['confirmation'],units='mm/turn' if mode=='advance' else 'dimensionless',
              predicted_constraints=dict(zip(KEYS,new[1:1+K])))
        return register(next_name(line),key,corr,'trial','P',data),check
    return None,check
if __name__=='__main__':
    if sys.argv[1]=='reserve':
        assert load_json(L/'opt_status.json')['job']=='C_S_007'
        reserve()
    elif sys.argv[1]=='switch':
        with exclusive(L/'trial.lock'):handover()
    else:raise ValueError('reserve or switch')
