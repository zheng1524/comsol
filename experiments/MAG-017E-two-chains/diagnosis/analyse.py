"""Read-only verification of saved responses and both sets of commercial-solver traces.
Run in an ordinary Python interpreter with NumPy. No solver dependencies or launch.
"""
from prepare import BASE as P, E, js, rows, sha
from pathlib import Path
import csv, json, numpy as np
S=E/'study'
B=E.parent/'MAG-017B'/'study'
X0='U120R'
X1='S150P'
CODES=['U120R','U120P','U150R','U150P','S120R','S120P','S150R','S150P']
EXTRA=['L150P','E150P','M150P']
VARS=['D4_mm','tilt2','drift2_mm2','weak2']
PRIMARY=['A','P','C0']
FILES={p.stem:js(p) for p in (P/'inputs').glob('*.json')}
DATA={p.stem:js(p) for p in (P/'runs').glob('*.json')}

def write(file,table):
    with (P/file).open('w',newline='',encoding='utf8') as f:
        w=csv.DictWriter(f,fieldnames=list(table[0]),lineterminator='\n')
        w.writeheader()
        w.writerows(table)

def near(x,y,tol=2.e-9):
    np.testing.assert_allclose(x,y,rtol=0.,atol=tol)

def read(tag):
    q=DATA[tag]
    f=P/'traces'/(tag+'.csv')
    assert sha(f)==q['trace_sha']
    return np.genfromtxt(f,delimiter=',',names=True)

def walk(x,k):
    y=np.diff(x[2*k:])
    v=np.diff(x[2*k::k])
    forward=y.clip(min=0.).sum()
    retreat=(-y).clip(min=0.).sum()
    assert len(v)==6
    near(v.sum(),forward-retreat)
    late=y[2*k:]
    return dict(D4_mm=v[-4:].mean(),S6_mm=v.sum(),forward6_mm=forward,back6_mm=retreat,
                positive4=int((v[-4:]>0.).sum()),forward_per4_mm=late.clip(min=0.).sum()/4,
                back_per4_mm=(-late).clip(min=0.).sum()/4)
def verify_one(tag,physics):
    v=DATA[tag]
    n,code=tag.split('-')
    assert v['name']==n and v['code']==code and v['grid']==FILES[n]['grid'] and v['physics']==physics
    k=int(code[1:-1])//3
    q=read(tag)
    assert len(q)==8*k+1 and v['steps']==(len(q)-1)*125
    near(q['ms'],np.arange(len(q))*3)
    w=walk(q['X_mm'],k)
    j=4*k
    a=q['N_over_W'][j:-1]
    w.update(tilt2=.5*(q['battery_roll_rad'][j:]**2+q['pcb_roll_rad'][j:]**2).mean(),
             drift2_mm2=((q['Z_mm'][j:]-q['Z_mm'][j])**2).mean(),weak2=(.1-a).clip(min=0.).dot((.1-a).clip(min=0.))/len(a),
             weak_frames=int((a<.1).sum()),peak4=a.max(),low_support4=a.min())
    for m,z in w.items():
        if m in v:near(v[m],z,2.e-12 if m in VARS else 2.e-8)
    near(np.diff(q['X_mm'][2*k::k]),v['cycles'])
    dq=np.diff(np.interp(np.arange(16,33)*k*.75,q['ms'],q['X_mm'])).reshape(4,4)
    near(dq.mean(0),v['phases4'])
    near(dq.sum()/4,v['D4_mm'])
    src=FILES[n]['old_outputs'] if code==X0 else []
    if src:
        near([v[t] for t in VARS[:len(src)]],src,1e-8)
        if n in ['O','A','B','P','Q','F']:assert v['reference_max_COM_mm']<1.e-6
    obs={m:v[m] for m in ('v4_mm_s','v6_mm_s','peak_load','min_load','peak_rigid_full_deg','mean_load',
         'weak6_full','min_J','max_J','depth','max_bond','elapsed_s','steps')}
    return dict(name=n,tag=FILES[n]['tag'],drive=code,**w,**obs,**{f'Q{i+1}':z for i,z in enumerate(v['phases4'])},
        flags='|'.join(v['flags']))

def paired(a,b,code):
    t,u=[DATA[n+'-'+code] for n in (a,b)]
    return dict(pair=b+'-'+a,drive=code,**{'delta_'+k:u[k]-t[k] for k in
       VARS+['S6_mm','forward6_mm','back6_mm','weak6_full','peak_load','peak_rigid_full_deg']},
       **{'delta_Q'+str(i+1):v for i,v in enumerate(np.subtract(u['phases4'],t['phases4']))})
def same_phase(na,nb):
    x,y=DATA[na],DATA[nb]
    return {m:y[m]-x[m] for m in VARS}

def summarize():
    load=js(P/'load_check.json')
    assert load['nodes_checked']==288 and load['magnetic_work_max_relative']<3.e-7 and load['G_error_T_m']<1.e-11
    expected={n+'-'+c for c in CODES+EXTRA for n in PRIMARY}
    expected.update(n+'-'+c for c in [X0,X1] for n in ['O','B','B0','F','Q'])
    expected.update(n+'-'+X1 for n in ['H0','H2','C7'])
    assert len(expected)==46 and set(DATA)==expected
    assert FILES['B0']['surfaces']==FILES['C0']['surfaces']
    for n in ['P','Q','F','O','B']:near(FILES[n]['angles'],FILES['A']['angles'])
    res=[verify_one(tag,load['physics']) for tag in sorted(expected)]
    write('outcomes.csv',res)
    pairs=[paired('A','P',c) for c in CODES+EXTRA]
    pairs+=[paired(a,b,c) for c in (X0,X1) for a,b in [('O','A'),('O','B'),('A','F'),('F','P'),('P','Q'),('A','Q'),('B0','C0')]]
    pairs+=[paired(a,b,X1) for a,b in [('C0','C7'),('H0','H2')]]
    write('changes.csv',pairs)
    edges=[]
    for f,na,nb in [('source','U'+k,'S'+k) for k in ('120R','120P','150R','150P')]+[
        ('period',s+'120'+k,s+'150'+k) for s in 'US' for k in 'RP']+[
        ('start',s+k+'R',s+k+'P') for s in 'US' for k in ('120','150')]+[
        ('reduce_circle','U150P','L150P'),('reduce_ellipse','M150P','E150P'),
        ('ellipse_high','U150P','M150P'),('ellipse_low','L150P','E150P'),('spatial','E150P','S150P')]:
        def diff(n):return same_phase(n+'-'+na,n+'-'+nb)
        for n in PRIMARY+['P-A']:
            d=diff(n) if n!='P-A' else {m:diff('P')[m]-diff('A')[m] for m in VARS}
            edges.append(dict(factor=f,name=n,base=na,new=nb,**{'delta_'+m:v for m,v in d.items()}))
    write('contrasts.csv',edges)
    print('Verified',len(res),'frozen traces,',len(pairs),'paired changes,',len(edges),'contrasts.')
    return res

def commercial():
    seeds={z['label']:z for z in rows(S/'configuration/seeds.csv')}
    hist={z['name']:z for z in rows(S/'reference/history.csv')}
    roots=['B0','C0','D0','N0','R0','G0','H0']
    audit=[]
    for n in roots+['H2','C7']:
        tag=FILES[n]['tag'] if n in ['H2','C7'] else n
        meta=js(S/'metrics'/(tag+'.json'))
        if n in roots:
            seed=seeds[n]
            assert seed['key']==meta['key'] and seed['table']==meta['sha_table']
            if n in FILES:assert [seed[m+'_hash'] for m in ('body','core1','core2')]==FILES[n]['surfaces']
        else:
            rec=js(S/'design'/(tag+'.json'))
            plan=js(S/'plans'/(tag+'.json'))
            assert rec['hashes']==FILES[n]['surfaces'] and rec['key']==meta['key']==plan['key']
            assert plan['table']==meta['sha_table']
        if n in FILES:near(meta['angles_deg'],FILES[n]['angles'],1e-7)
        def record(code,traj,step,f):
            k=(120 if code==X0 else 150)//step
            w=walk(traj,k)
            if n in hist:
                which='old' if code==X0 else 'now'
                near(w['S6_mm'],float(hist[n][which+'_first6_mm']))
                near(4*w['D4_mm'],float(hist[n][which+'_last4_mm']))
            model=DATA.get(n+'-'+code,{})
            audit.append(dict(name=n,source=tag if code==X1 else hist[n]['old'],drive=code,
              dt_output_ms=step,**w,explicit_D4_mm=model.get('D4_mm',''),explicit_S6_mm=model.get('S6_mm',''),
              roll_peak_deg=meta['roll_deg'] if code==X1 else '',peak_over_W=meta['peak_bw'] if code==X1 else '',
              failed_017E=','.join(meta['failed']) if code==X1 else '',design_key=meta['key'],
              material=meta['sha_table'],trace_sha=sha(f)))
        if n in hist:
            old=hist[n]['old']
            prev=js(B/'runs'/(old+'.json'))
            assert prev['key']==meta['key'] and prev['table']==meta['sha_table']
            assert prev['mesh']==seed['lattice'] and prev['state']=='solved' and not prev['trace']['retimed']
            near(prev['M_A_m'],json.loads(seed['M_A_m']),1.e-6)
            f=B/'evidence'/(old+'.npz')
            with np.load(f,allow_pickle=False) as z:
                near(z['data'][:,0],np.arange(321)*.003,1e-8)
                near(z['cm'][:,0],z['data'][:,2]/z['data'][:,1]*1000,1e-7)
                record(X0,z['cm'][:,0],3,f)
        f=S/'traces'/(tag+'.csv')
        tr=np.genfromtxt(f,delimiter=',',names=True)
        near(tr['ms'],np.arange(1201))
        near(np.diff(tr['X_mm'][300::150]),meta['dx'])
        near(tr['X_mm'][-1]-tr['X_mm'][300],meta['S6_mm'])
        near(np.max(tr['N_over_W'][300:]),meta['peak_bw'])
        near(np.max(abs(tr['roll_deg'])),meta['roll_deg'])
        record(X1,tr['X_mm'],1,f)
    write('comsol.csv',audit)
    print('Verified',len(audit),'archived COMSOL trajectories.')
    return audit

def dense():
    scores=[]
    per_node=[]
    records=[]
    for n in ('A','P'):
        tag=n+'-'+X0
        f=P/'dense'/(tag+'.npz')
        summ=js(f.with_suffix('.json'))
        assert sha(f)==summ['sha'] and summ['physics']==DATA[tag]['physics'] and summ['grid']==FILES[n]['grid']
        with np.load(f,allow_pickle=False) as z:
            t=z['support2Tto8T']
        assert len(t)==30000 and np.isfinite(t).all()
        near(t[::125],read(tag)['N_over_W'][80:-1])
        near(np.mean((.1-t).clip(min=0)**2),DATA[tag]['weak6_full'],1.e-12)
        s=t[10000:]
        loss=(.1-s).clip(min=0)**2
        v=loss.reshape(-1,125).mean(0)
        scores.append(v)
        per_node.append(loss)
        near(v[0],DATA[tag]['weak2'],1.e-12)
        near(v.mean(),summ['weak4_full'],1.e-12)
        a=loss.reshape(4,-1).mean(1)
        near(a,summ['weak_each_cycle'],1.e-12)
        records.append(dict(name=n,weak_3ms=v[0],weak_dense=v.mean(),weak_ms=(s<.1).sum()*.024,
          min_load=s.min(),peak_load=s.max(),**{f'cycle{i+5}':z for i,z in enumerate(a)}))
    u,v=scores
    write('sampling.csv',[dict(offset_ms=i*.024,A=u[i],P=v[i],delta=v[i]-u[i]) for i in range(125)])
    write('dense_summary.csv',records)
    out=[]
    for stride in (1,2,5,10,20,25,40,50,100,125):
        a,b=[float(z[::stride].mean()) for z in per_node]
        out.append(dict(stride=stride,interval_ms=stride*.024,A=a,P=b,relative_percent=(b/a-1)*100))
    write('readout_intervals.csv',out)
    print('Weak-support P-A, 3ms vs every 0.024ms',v[0]-u[0],v.mean()-u.mean(),'lower for',sum(v<u),'of 125 offsets.')
    return records

if __name__=='__main__':
    assert __debug__
    res=summarize()
    hist=commercial()
    details=dense()
    errors=[m for m in DATA.values() if 'reference_error' in m]
    verdict=dict(unique_cases=len(res),dense_repeats=len(details),total_runs=len(res)+len(details),
      trace_frames=sum(v['steps']//125+1 for v in DATA.values()),commercial_archives=len(hist),
      reference_count=len(errors),max_abs_D_error=max(v['reference_error'][0] for v in errors),
      max_abs_risk_error=max(max(v['reference_error'][1:],default=0.) for v in errors),
      max_abs_cm_mm=max(v.get('reference_max_COM_mm',0.) for v in errors),
      flags={k:v['flags'] for k,v in DATA.items() if v['flags']},
      march_seconds=sum(v['elapsed_s'] for v in DATA.values())+sum(js(f)['elapsed_s'] for f in (P/'dense').glob('*.json')))
    assert verdict['total_runs']==js(P/'followup.json')['total_limit']
    (P/'checks.json').write_text(json.dumps(verdict,indent=2)+'\n',encoding='utf8',newline='\n')
    print(verdict)
