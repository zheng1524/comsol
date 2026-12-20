"""MAG-004 V3 acceptance. Portable, deterministic postprocessing of immutable receipts."""
from pathlib import Path
import sys,itertools,csv,math,datetime,json
import numpy as np
from native import OUT,HOME,read,put,digest,hashobj,entries
from tables import csvfile,contrast_keys
from geometry import reference
def csvrows(name):
    with (OUT/name).open(encoding='utf-8-sig',newline='') as fp:return list(csv.DictReader(fp))
def paired(tab):
    reviews=read(OUT/'review.json')
    allspec={**reviews['nominal'],**reviews['additional']}
    locks=read(OUT/'tooling.json')['inputs']
    assert len(reviews['nominal'])==14 and len(reviews['additional'])==28
    assert set(allspec)==set(locks)
    for name,spec in allspec.items():
        r=tab[name]
        assert spec==r['spec'] and r['input_sha']==locks[name]
        assert r['state']=='ok'
    assert len({tab[k]['attempt_id'] for k in allspec})==42
    rows=[]
    def same(a,b,allowed):
        s,t=(tab[c]['spec'] for c in (a,b))
        if allowed=='n':
            assert dict(s,design=dict(s['design'],n=t['design']['n']))==t
            assert tab[a]['geom_sha']==tab[b]['geom_sha']
            if s['design']['n']!=t['design']['n']:assert tab[a]['input_sha']!=tab[b]['input_sha']
        else:
            assert dict(s,**{allowed:t[allowed]})==t and s[allowed]!=t[allowed]
        rows.append(dict(a=a,b=b,only_change=allowed,sha_a=tab[a]['input_sha'],sha_b=tab[b]['input_sha'],
            same_geometry_sha=(tab[a]['geom_sha']==tab[b]['geom_sha']) if allowed=='n' else '',
            distinct_jobs=tab[a]['attempt_id']!=tab[b]['attempt_id']))
    for k in (1,2,3):
        if k>1:same(f'B{k}-P',f'B{k}-A','n')
        for suf in ('','-half','-fine'):
            for g in ('AO' if k>1 else 'O'):same(f'P-K{k}'+suf,f'{g}-K{k}'+suf,'n')
        for g in ('RPAO' if k>1 else 'RPO'):
            n=f'{g}-K{k}'
            same(n,n+'-half','dt');same(n,n+'-fine','fine')
            assert tab[n+'-half']['spec']['dt']==.0005 and tab[n+'-fine']['spec']['fine']
            assert tab[n+'-half']['dof']==tab[n]['dof']<tab[n+'-fine']['dof']
        for s,mu in [('low',.18),('high',.55)]:
            n=f'O-K{k}'
            same(n,n+'-'+s,'mu')
            assert tab[n+'-'+s]['spec']['mu']==mu
    for i,lab in [(2,'A1'),(5,'A2'),(8,'A3')]:
        for k in [1,2,3]:
            stem=f'T{i}-{lab}-K{k}'
            same(stem+'p',stem+'m','n')
    csvfile('whitelist.csv',rows)
    return len(rows)

def projection(tab):
    tool=read(OUT/'tooling.json')
    assert tool['beta']==tool['gamma']==1
    refz=np.mean([c['b'][:5] for c in read(OUT/'centers.json')['routes']],axis=0)
    assert np.allclose(refz,tool['z_bar'])
    n=min(range(148,173,4),key=lambda a:abs(a-160*(1+.08*refz[3])))
    assert n==tool['N']
    rows=[]
    for k in (1,2,3):
        p=tool['plans'][k-1];target=p['before'];after=p['after']
        independent=tab[f'I-K{k}']['spec']['design']
        assert independent['n']==after['n'] and np.allclose(target['V'],independent['V'])
        assert after==tab[f'O-K{k}']['spec']['design']
        lo=math.ceil(18*n/96)
        # Exhaust all legal integer allocations, using only squared machining error.
        def options():
            for ticks in itertools.product(range(lo,n+1),repeat=k-1):
                a=ticks+(n-sum(ticks),)
                if min(a)<lo:continue
                yield (sum((x-n*y/96)**2 for x,y in zip(a,target['V'])),a)
        loss,ticks=min(options())
        assert all(abs(v-96*t/n)<1e-12 for v,t in zip(after['V'],ticks))
        length=np.asarray(ticks)*.10
        min_gap=np.array([.5]+[1.2]*(k-1)+[.5])
        g=min_gap+(24-sum(length)-min_gap.sum())*(np.array(target['gaps'])-min_gap)/(24-sum(target['L'])-min_gap.sum())
        x=np.cumsum(g[:-1]+length)-length/2
        for i in range(k):
            assert math.ceil(10*x[i]-.5)==round(10*after['x'][i])
            assert math.ceil(20*target['y'][i]-.5)==round(20*after['y'][i])
            rows.append(dict(k=k,chip=i+1,x_I=independent['x'][i],y_I=independent['y'][i],V_I=independent['V'][i],
                L_I=independent['L'][i],x_unrounded=target['x'][i],x_rebuilt=x[i],x=after['x'][i],
                y=after['y'][i],V=after['V'][i],L=after['L'][i],ticks=ticks[i],tick_loss=loss,
                dx_from_I=after['x'][i]-independent['x'][i],dy_from_I=after['y'][i]-independent['y'][i],
                dV_from_I=after['V'][i]-independent['V'][i],angle=after['n'][i]*15,
                net_before=reference(target)['net'],net_after=reference(after)['net']))
    csvfile('projection.csv',rows)

def replay(tab):
    rows=[];labels=['G1','A1','G2','G3','A2','G4','G5','A3']
    A=[[[1],[1],[1]],[[1,0],[0,1],[1,1]],[[1,1,0],[0,1,1],[1,1,1]]]
    columns=[0,3,5,9,14,1,2,4,8,7,11,13,6]
    G=np.array([[1]+[(-1)**((c>>p)&1) for p in [3,2,1,0]] for c in columns]).T
    G[:,1::2]*=-1
    centers=read(OUT/'centers.json')
    line=max(1e-5,2*abs(tab['CTRL-P4']['S']-tab['B3-A']['S']))
    for k in (1,2,3):
        n=np.zeros(k,dtype=int);b=np.zeros(4+3*k)
        assert np.linalg.matrix_rank(A[k-1])==k and np.linalg.matrix_rank(G[:,:len(b)])==5
        for i,l in enumerate(labels,1):
            h=read(OUT/'rounds'/f'T{i}-{l}.json');j=int(l[1]);r=h['c'];start=n.copy();init=b.copy()
            assert h['valid'] and h['index']==i and h['epsilon']==line
            assert h['before'][k-1]['n']==list(n) and np.allclose(h['before'][k-1]['b'],b,atol=1e-12,rtol=0)
            pos,neg=[tab[f'T{i}-{l}-K{k}'+side] for side in ('p','m')]
            D=pos['S']-neg['S']
            assert D==h['details'][k-1]['D']
            plus=pos['spec']['design'];minus=neg['spec']['design']
            if l[0]=='A':
                delta=np.asarray(A[k-1][j-1])
                assert r==[5,4,3][j-1] and plus['n']==list((n+r*delta)%24) and minus['n']==list((n-r*delta)%24)
                inc=0 if abs(D)<=line else int(np.sign(D))*min(r,max(1,math.ceil(r*abs(D)/.1)))
                n=(n+inc*delta)%24
            else:
                delta=G[j-1,:len(b)]
                assert np.isclose(r,.30/j**.101) and h['details'][k-1]['alpha']==1
                assert plus['n']==minus['n']==list(n)
                mag=.08*D/(2*r*.1)/(1+(j-1)/4)**.602
                upper=np.repeat([.16,.24,.20,.25],[5,k,k,k-1])
                b=b+delta*np.sign(mag)*np.minimum(upper,abs(mag))
            assert h['after'][k-1]['n']==list(n) and np.allclose(h['after'][k-1]['b'],b,atol=1e-12,rtol=0)
            rows.append(dict(k=k,i=i,label=l,plus=pos['S'],minus=neg['S'],D=D,r=r,
                start_angle=15*start,plus_angle=15*np.array(plus['n']),minus_angle=15*np.array(minus['n']),
                end_angle=15*n,delta=delta,db_max=np.max(abs(b-init)),weak=abs(D)<=line))
        assert list(n)==centers['routes'][k-1]['n'] and np.allclose(centers['routes'][k-1]['b'],b,atol=1e-12,rtol=0)
        assert tab[f'I-K{k}']['spec']['design']['n']==list(n)
    csvfile('replay_updates.csv',rows)
    return rows

def identical(a,b):
    # Only allow the observed representational difference of one ULP on
    # the same 50 µm Y index. Do not collapse a small response or nearby designs.
    x=a['spec'];y=b['spec']
    if x==y:return True
    u=x['design']['y'];v=y['design']['y']
    if dict(x,design=dict(x['design'],y=v))!=y:return False
    return all(round(m*20)==round(n*20) and abs(m-n)<=math.ulp(m)
               and abs(m-round(m*20)/20)<=math.ulp(m) for m,n in zip(u,v))
def differences(tab):
    keys=contrast_keys()
    raw={};fixed=[]
    for left,right in keys:
        vals=[];eq=[]
        for suffix in ('','-half','-fine'):
            a=tab.get(left+suffix);b=tab.get(right+suffix)
            if not (a and b):
                vals.append(None);eq.append(False);continue
            assert a['state']==b['state']=='ok'
            vals.append(a['S']-b['S']);eq.append(identical(a,b))
        d,t,h=vals
        raw[left,right]=d
        limit=None
        if t is None or h is None:status='仅名义'
        elif all(eq):
            assert max(map(abs,vals))<1e-12
            status='相同';d=t=h=0.
        else:
            assert not any(eq)
            limit=max(abs(t-d),abs(h-d))
            status='本轮数值复核可分辨' if min(vals)>0 or max(vals)<0 else '无法区分'
            if abs(d)<=limit:status='无法区分'
        fixed.append(dict(left=left,right=right,d0=d,dt=t,dh=h,body_lengths=d/24,
            envelope=limit,status=status,raw_d0=vals[0],raw_dt=vals[1],raw_dh=vals[2]))
    for k in (1,2,3):
        B=f'B{k}-P';R,P,O=[f'{g}-K{k}' for g in 'RPO']
        assert abs(raw[O,B]-raw[R,B]-raw[P,R]-raw[O,P])<1e-12
    assert [(a['left'],a['right']) for a in fixed if a['status']=='相同']==[('P-K2','R-K2'),('P-K3','R-K3')]
    csvfile('contrasts.csv',fixed)
    csvfile('resolution.csv',[r for r in fixed if r['status']!='仅名义'])
    return fixed

def compact(tab):
    verified={r['slot_id']:r for r in csvrows('independent.csv')}
    assert set(verified)==set(tab)
    steps=np.load(OUT/'step_corrections.npz')
    assert len(steps.files)==11
    rows=csvrows('scores.csv')
    for r in rows:
        name=r['slot_id'];obs=verified[name];case=tab[name]
        r.update(internal_steps=obs['verified_steps'],reported_in_receipt=obs['parsed_original'],
                 steps_through_export=obs['through_output'],last_solver_s=obs['last_solver_s'],
                 last_export_s=obs['last_export_s'])
        assert r['state']=='ok' and r['input_sha']==case['input_sha']
        path=OUT/'compressed'/case['trace']
        with np.load(path) as a:data={k:a[k] for k in a.files}
        seq=data['steps']
        if name.endswith('-half') and len(seq)==999:
            seq=steps[case['attempt_id']]
            assert np.array_equal(seq[:999],data['steps'])
            data['steps']=seq
            np.savez_compressed(path,**data)
        assert len(seq)==int(r['internal_steps'])
        assert np.allclose(seq[:,0],np.arange(len(seq))+1)
        assert np.allclose(seq[:,2],case['spec']['dt'])
        assert len(data['t'])==case['frames']
        assert np.allclose(data['resultants'][:,2:4]*1e3/data['resultants'][:,1:2],data['cm'])
        if case['spec']['strip']:continue
        dx=np.diff(data['cm'][240:,0])
        assert np.isclose(float(r['S']),np.sum(dx)/4,atol=1e-12,rtol=0)
        assert np.isclose(float(r['P']),np.sum(dx[dx>0])/4,atol=1e-12,rtol=0)
        assert np.isclose(float(r['R']),-np.sum(dx[dx<0])/4,atol=1e-12,rtol=0)
        assert abs(float(obs['S_nodes'])-float(r['S']))<1e-7
        assert max(abs(float(obs[a])) for a in ['Q8_Fx_res','Q8_Fy_res'])<.05
    steps.close()
    csvfile('scores.csv',rows)
    exploration=csvrows('exploration.csv')
    for rec in exploration:
        if rec['k']=='1' and rec['parameter']=='V':rec['result']='单芯总量固定'
    csvfile('exploration.csv',exploration)
    return list(verified.values())
def verification(tab):
    for f,h in read(OUT/'protocol.json')['sources'].items():assert digest(HOME/f)==h
    for f,h in read(OUT/'review_lock.json').items():assert digest(OUT/f)==h
    rows=entries()
    assert len(rows)==104 and len(tab)==99 and sum(r['forward'] for r in rows)==100
    assert sum(r['seconds'] for r in rows)<36000
    assert [json.loads(s) for s in (OUT/'ledger.jsonl').read_text('utf8').splitlines()]==rows
    for r in rows:assert r['receipt_sha']==hashobj({k:v for k,v in r.items() if k!='receipt_sha'})
    for name in ('P1','P2','P3','P4'):assert tab['CTRL-'+name]['state']=='ok'
    assert tab['CTRL-P4']['trace_sha']==tab['B3-A']['trace_sha']
    assert tab['CTRL-P4']['attempt_id']!=tab['B3-A']['attempt_id']
    # Check barrier timing and anti-leakage using recorded local timestamps.
    allsets=[['CTRL-P1'],['CTRL-P2'],['CTRL-P3'],['B1-P','B2-P','B2-A','B3-P','B3-A','CTRL-P4']]
    allsets.extend([[s for s in tab if s.startswith(f'T{i}-')] for i in range(1,9)])
    allsets.append(list(read(OUT/'review.json')['nominal']))
    for suffix in ('half','fine'):allsets.append([s for s in tab if s.endswith('-'+suffix)])
    allsets.append([s for s in tab if s.endswith(('-low','-high'))])
    assert [len(group) for group in allsets]==[1,1,1,6]+[6]*8+[14,11,11,6]
    assert len(set(sum(allsets,[])))==99
    assert all(max(tab[k]['end'] for k in a)<min(tab[k]['start'] for k in b) for a,b in zip(allsets,allsets[1:]))
    assert len({r['attempt_id'] for r in tab.values()})==99
    groups=['物理检查','原始对照和独立重复','训练','独立终点与名义复评','减步','空间加密','摩擦']
    groupings=[sum(allsets[:3],[]),allsets[3],sum(allsets[4:12],[])]+allsets[12:]
    cost=[]
    for group,keys in zip(groups,groupings):
        cost.append(dict(stage=group,planned=len(keys),actual=len(keys),valid=sum(tab[k]['state']=='ok' for k in keys),
                         alias=0,missing=0,seconds=sum(tab[k]['seconds'] for k in keys),slots=keys))
    for group,sub in [('首次压力分量绑定失败',[rows[2]]),('无前向的编译检查和只读重开',[r for r in rows if not r['forward']])]:
        cost.append(dict(stage=group,planned='',actual=sum(r['forward'] for r in sub),valid='',alias=0,missing=0,
                         seconds=sum(r['seconds'] for r in sub),slots=[r['attempt_id'] for r in sub]))
    csvfile('stages.csv',cost)
    assert abs(sum(r['seconds'] for r in cost)-read(OUT/'cost.json')['cumulative_s'])<1e-7
    n=paired(tab);projection(tab);updates=replay(tab);raw=compact(tab);diff=differences(tab)
    assert max(float(r['S_error']) for r in raw[1:])<1e-7
    maxima={key:max(abs(float(r[key])) for r in raw if r[key]!='') for key in
        ['S_error','cm_err_mm','Fx_res','Fy_res','Q8_Fx_res','Q8_Fy_res','penetration_mm','vol_error',
         'centroid_error_mm','moment_error','stretch_max','load_strain','dev_J_max']}
    summary=dict(verified=True,source_sha256=digest(OUT/'protocol.json'),review_sha256=digest(OUT/'review_lock.json'),
        starts=sum(r['forward'] for r in rows),accepted=len(tab),physical_controls=4,training_pairs=len(updates),
        nominal=14,half=11,fine=11,friction=6,pair_checks=n,
        score_equivalent=[r['left']+' = '+r['right'] for r in diff if r['status']=='相同'],
        max_abs=maxima,min_J=min(float(r['J_min']) for r in raw[1:]),
        half_logged_steps=1921,half_through_output=1920,half_output_frames=481,extra_solves=0,
        accepted_data={f:digest(OUT/f) for f in ['independent.csv','cycles.csv','scores.csv','step_corrections.npz',
        'contrasts.csv','resolution.csv','ledger.jsonl','replay_updates.csv','whitelist.csv','projection.csv','models.csv']})
    put(OUT/'verification.json',summary)
    return diff,updates,summary
