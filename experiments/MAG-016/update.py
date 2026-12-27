"""One constrained ascent from the two native terminal adjoints. Predictions precede validation."""
from shape import *
from judge import *

def rec(label):return read(TRIAL/(label+'.json'))
def audit(label):return read(AUD/(label+'.json'))
def track(label):return load(OUT/'tracks'/(label+'.npz'))

def extract():
    a4,a8=rec('T4'),rec('T8')
    assert a4['settings']==a8['settings'] and a4['key']==a8['key']==restore('S00')[2]['key']
    assert a4['end']==.48 and a8['end']==.96
    for r in [a4,a8]:
        assert r['mode']=='mixed-longfield' and r['dt']==P['dt_s'] and r['state']=='solved'
        assert r['measure']['contact_norm']>0 and r['measure']['history_norm']>0
        assert r['trace']['backward_last'][1]==0
        if not audit(r['label'])['ok']:raise ValueError('baseline stability '+r['label'])
    b4,b8=track('T4'),track('T8')
    diff=b8['cm'][:161]-b4['cm']
    h4,h8=[load(OUT/'adjoint'/(tag+'.npz')) for tag in ['T4','T8']]
    z=(h8['table']-h4['table'])/4
    dx=(h8['direct']-h4['direct'])/4
    assert sha(h8['table'])==a8['measure']['adjoint_sha'] and sha(h4['table'])==a4['measure']['adjoint_sha']
    D=audit('T8')['values'][0]
    Dterm=(a8['measure']['terminal_mm']-a4['measure']['terminal_mm'])/4
    history=dict(adjoint_endpoint_D=Dterm,baseline_D=D,repeat_D_error=abs(Dterm-D),max_cm_mm=abs(diff).max(0),
                 max_nm=abs(b8['nm'][:161]-b4['nm']).max(),max_load_weight=abs(b8['ratio'][:161]-b4['ratio']).max(),
                 table_norm=np.linalg.norm(z),history_norm=np.linalg.norm(z-dx),direct_norm=np.linalg.norm(dx),
                 norm_by_channel=np.linalg.norm(z,axis=0))
    put(OUT/'history.json',history)
    assert abs(Dterm-D)<.001 and history['max_cm_mm'].max()<.005 and np.isfinite(z).all()
    return z,dx,history

def gradients(z):
    d,a,r=restore('S00')
    raw=pullback(z)
    charts=[Chart(k,f,raw[k]) for k,f in enumerate(a)]
    return charts

def save_gradient(charts):
    g=np.stack([c.g for c in charts])
    pack(OUT/'gradient.npz',g=g)
    # Local score per virtual smoothed normal edit. Projection of old templates is done afterwards.
    put(OUT/'metric.json',[c.info for c in charts])
    for c in charts:
        # Derivative for a 1-mm virtual local normal lift (2-mm Gaussian radius sigma)
        # centered on each site. Include induced volume shifts, but no template projection.
        norm=np.sum(np.exp(-.5*(np.arange(-14,15)*H/2.)**2))**3
        local=blur(c.g*c.lift)*norm
        pack(OUT/'surface'/('part%d.npz'%c.k),points=c.p,weight=c.area,score=interp(local,iw=c.iw),local=local,proposal=c.linear,
             old=c.old,step=c.step,active=(c.lift>0))
    return sha(g)

def group(charts,indices,name,z,dx):
    d,a,r=restore('S00')
    group_area=sum(charts[k].area.sum() for k in indices)
    rms=np.sqrt(sum(charts[k].area@(charts[k].linear**2) for k in indices)/group_area)
    if rms<1.e-13:raise ValueError('vanishing gradient '+name)
    t=P['rms_target_mm']/rms
    t=min(t,P['peak_mm']/max(abs(charts[k].linear).max() for k in indices))
    attempts=[]
    for j in range(10):
        out=[];hold=[];level=[];peak=0.;fail=[]
        for sign,side in [(1,'plus'),(-1,'minus')]:
            q=list(a);stats={};label=name+'_'+side
            for k in indices:
                c=charts[k]
                q[k],corr=c.repair(t*sign)
                stats[k]=dict(**c.measure(q[k]),**corr)
                peak=max(peak,stats[k]['peak'])
                if stats[k]['rms']>1.e-4 and abs(stats[k]['old_cos'])>P['old_cos_limit']:
                    fail.append('old projection '+str(k))
            q=np.stack(q)
            geo=inspect(d,q)
            if not geo['ok']:fail.append(geo['reason'])
            parts=[inner(charts[k].g,q[k]-a[k]) for k in range(3)]
            hold.append((q,geo))
            out.append(dict(name=label,sign=sign,parts=stats,delta_pred=sum(parts),by_part=parts,volume=geo['cores'],gel=geo['gel']))
        if peak>P['peak_mm']+1e-7:fail.append('peak')
        if out[0]['delta_pred']<=0 or out[1]['delta_pred']>=0:fail.append('repaired sign')
        attempts.append(dict(t=t,peak=peak,fail=fail))
        if not fail:break
        t*=min(.68,.9*P['peak_mm']/max(peak,1e-15))
    else:raise ValueError('admissible step unavailable '+name+' '+str(fail))
    g0=mesh('S00')
    for row,(q,geo) in zip(out,hold):
        label=row['name']
        np.testing.assert_allclose(geo['cores'],r['geometry']['cores'],atol=2e-6,rtol=0)
        assert abs(geo['gel']-10400)<6e-6
        item=save(label,d,q,geo,parent=r['key'],sign=row['sign'],source='adjoint gradient')
        info=build(label)
        m=mesh(label)
        for key in ('x','e','ids','M','rho','axis'):np.testing.assert_array_equal(g0[key],m[key])
        delta=m['tb'][:,:9]-g0['tb'][:,:9]
        row.update(key=item['key'],table=info['table'],delta_table=inner(z,delta),direct=inner(dx,delta),
                   design_hash=filehash(OUT/'design'/(label+'.npz')))
    pair={k:out[0][k]-out[1][k] for k in ['delta_pred','delta_table','direct']}
    return dict(name=name,indices=indices,attempts=attempts,scale=t,nominal_rms_mm=t*rms,arms=out,
                **pair,history=pair['delta_table']-pair['direct'])

def timing():
    bases=[]
    for tag in ['T4','T8']:
        r=rec(tag);n=r['trace']['last'][0]
        tr=r.get('progress',[])
        # Entire setup + first observation at or near end of forward branch.
        f=[p for p in tr if p[1]<=n]
        if not f:continue
        y=max(f,key=lambda p:p[1])
        bases.append(dict(source=tag,forward_s=y[0],steps=y[1],scaled_s=y[0]*960/y[1]))
    estimate=max(1200,max((v['scaled_s'] for v in bases),default=4100))*1.08+70
    rest=remain()
    # At most two parallel runs in one batch. Always use the same parent.
    mode=('separate' if rest>=2*estimate+230 else 'joint' if rest>=(estimate-70)/1.08+170 else 'predictions_only')
    return dict(asof=now(),samples=bases,remaining_s=rest,estimate_s=estimate,choice=mode)

def predict():
    p=OUT/'prediction.json'
    if p.exists():return read(p)
    z,dx,hist=extract()
    c=gradients(z)
    key=save_gradient(c)
    plan=timing()
    cases={'shell':[0],'cores':[1,2]} if plan['choice']=='separate' else {'joint':[0,1,2]}
    pairs=[group(c,v,k,z,dx) for k,v in cases.items()]
    assert not any(row['name']!='S00' for row in ledger()['items'])
    proof=dict(at=now(),epoch=time.time(),gradient=key,objective='D=(Xcm(8T)-Xcm(4T))/4, mm/cycle',
        settings=rec('T8')['settings'],history=hist,budget=plan,pairs=pairs,
        endpoints={tag:rec(tag)['code'] for tag in ['T4','T8']},protocol=filehash(ROOT/'protocol.json'))
    put(p,proof)
    write(OUT/'prediction.sha256.md',filehash(p)+'  prediction.json\n')
    return read(p)

def compare(pair,hist):
    rows=pair['arms'];p,m=[r['name'] for r in rows];baseline=hist['baseline_D']
    ans=dict(group=pair['name'],plus=p,minus=m,predicted=pair['delta_pred'],projected=pair['delta_table'],direct=pair['direct'],
             history=pair['history'],status='pending',supported=False)
    for row in rows:
        if not (TRIAL/(row['name']+'.json')).exists():return ans
        a=rec(row['name'])
        if a['state']!='solved':
            ans['status']='run_failed' if a['state']=='failed' else 'pending'
            return ans
        assert a['mode']=='mixed-forward' and a['key']==row['key'] and a['settings']==rec('T8')['settings']
        if not (AUD/(row['name']+'.json')).exists():return ans
    u,v=audit(p),audit(m)
    plus,minus=u['values'][0],v['values'][0]
    obs=plus-minus;pred=pair['delta_pred']
    checks=dict(empirical=.003,even=2*abs(plus+minus-2*baseline),repeat=5*hist['repeat_D_error'],
                mapping=2*abs(pair['delta_pred']-pair['delta_table']),quantization=1e-6)
    floor=max(checks.values());ratio=obs/pred
    passed=u['ok'] and v['ok'] and audit('T8')['ok']
    if not passed:status='stability'
    elif min(abs(pred),abs(obs))<=floor:status='low_signal'
    elif ratio<0:status='opposite'
    elif .8<=ratio<=1.25:status='close'
    elif .5<=ratio<=2:status='direction'
    else:status='magnitude'
    ans.update(Dplus=plus,Dminus=minus,observed=obs,error=obs-pred,ratio=ratio,
        even=plus+minus-2*baseline,delta_plus=plus-baseline,delta_minus=minus-baseline,
        floor=floor,floor_terms=checks,same_sign=bool(obs*pred>0),stable=passed,status=status,supported=status in ('direction','close'))
    return ans
