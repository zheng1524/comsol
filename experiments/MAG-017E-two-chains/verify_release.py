"""Portable recheck with NumPy only. Never reads raw logs, native code or model functions."""
from pathlib import Path
import sys,csv,json,hashlib
import numpy as np
S=Path(__file__).resolve().parent/'study'
def obj(path):return json.loads((S/path).read_text(encoding='utf-8-sig'))
def rows(path):
    with (S/path).open(encoding='utf-8-sig') as f:return list(csv.DictReader(f))
def sha(path):return hashlib.sha256((S/path).read_bytes()).hexdigest()
def v(n):return obj('metrics/'+n+'.json')
def plan(n):return obj('plans/'+n+'.json')
def close(a,b,eps=3.e-8):
    np.testing.assert_allclose(a,b,rtol=0,atol=eps)
def check(n):
    record=v(n)
    tr=np.genfromtxt(S/'traces'/(n+'.csv'),names=True,delimiter=',')
    assert np.array_equal(tr['ms'],np.arange(1201))
    cols={k:tr[k] for k in tr.dtype.names}
    for key in cols.keys()-{'cop_ref_mm','low_share'}:assert np.isfinite(cols[key]).all()
    x=cols['X_mm'];z=cols['Z_mm'];r=cols['N_over_W'];cp=cols['cop_ref_mm'];rot=cols['roll_deg']
    close(x-x[300],cols['dx_since_300_mm'])
    dx=np.diff(x[300::150]);dz=np.diff(z[300::150]);net=x[-1]-x[300]
    back=np.sum(np.maximum(0.,-np.diff(x[300:])).reshape(6,150),axis=1)
    close(dx,record['dx']);close(dz,record['dz']);close(back,record['back']);close(dx.sum(),net)
    close([net,x[300],x[-1]],[record[k] for k in ('S6_mm','X300','X1200')])
    if len(n)==2:
        t=[q for q in rows('screen/cycles.csv') if q['code']==n]
        a=obj(f'screen/checks/{n}.json')
        assert a['log_sha']==record['log_sha'] and a['steps']==record['nsteps']
    else:
        t=rows(f'children/{n}/cycles.csv')
        a=obj(f'children/{n}/audit.json');p=plan(n)
        assert a['verification']=='AUDITED' and a['steps']['ok']
        assert a['plan_digest']==sha(f'plans/{n}.json')
        assert a['log_sha']==record['log_sha'] and a['manifest']['key']==p['key']==record['key']
        assert p['table']==record['sha_table'] and p['angles_deg']==record['angles_deg']
        assert v(p['parent'])['key']==p['parent_key'] and v(p['parent'])['log_sha']==p['parent_log_sha']
        for k,d,e in [('import','imports','json'),('patch','patches','npz'),('design','design','json')]:
            assert p[k+'_sha']==sha(f'{d}/{n}.{e}')
        close(np.linalg.norm([z['rms']/.01 for z in p['changes']]+[d/.2 for d in p['angle_change_deg']]),p['actual_radius'])
        for f in p['changes']:close(f['added'],f['removed'],1.e-5)
        if p['radius'] is not None:assert p['actual_radius']<=p['radius']+1e-8
        assert p['time_epoch']>=obj('budget.json')['start_epoch']
    assert len(t)==6 and [int(k['cycle']) for k in t]==list(range(1,7))
    close(dx,[float(q['dx_mm']) for q in t]);close(dz,[float(q['dz_mm']) for q in t])
    close(back,[float(q['backtrack_mm']) for q in t])
    slip=np.array([float(q['slip_mm']) for q in t])
    close(slip.sum(),record['slip_mm'])
    # Scan candidate end times first and include native pre-start samples.
    rise=np.zeros(1201);span=np.zeros(1201)
    for i in range(1,len(r)):
        for j in range(max(0,i-6),i):
            rise[i]=max(rise[i],r[i]-r[j])
            if min(r[i],r[j])>=.10 and max(r[i],r[j])>=2:
                assert np.isfinite(cp[i]+cp[j])
                span[i]=max(span[i],abs(cp[i]-cp[j]))
    weak=np.zeros(len(r),dtype=bool)
    for i in range(6,len(r)):
        if max(r[i-6:i+1])<.05:weak[i-6:i+1]=True
    d=slice(300,None);tail=slice(270,300)
    exceed={'impact_peak':r>3.,'impact_rise':rise>2.,'loaded_transfer':span>40.,
            'prolonged_unloading':weak,'flight':r<=1.e-8}
    tests={k:not s[d].any() for k,s in exceed.items()}
    tests['preload_settled']=not any(s[tail].any() for s in exceed.values())
    peak=r[d].max()
    close(rise,cols['positive_rise_W']);close(span,cols['loaded_transfer_mm'])
    close([peak,max(rise[d]),max(span[d]),max(abs(rot)),min(r[d])],
        [record[k] for k in ('peak_bw','rise_bw','loaded_shift_mm','roll_deg','min_bw')])
    assert 300+np.argmax(r[d])==record['peak_ms'] and abs(rot).argmax()==record['roll_at']
    close(rot[record['roll_at']],record['roll_signed'])
    assert record['over_tilt_n']==sum(abs(rot)>12.) and record['zero_n']==sum(r[d]<=1.e-8)
    assert 300+np.argmax(rise[d])==record['rise_end_ms']
    close(max(rise[d]),r[record['rise_end_ms']]-r[record['rise_start_ms']])
    side=max(max(abs(z[i:]-z[i])) for i in [300,600]);close(side,record['side_mm'])
    fast=(abs(dz)>.35)&(slip>.5)
    slide=any(fast[:-1]&fast[1:]&(dz[1:]*dz[:-1]>0))
    late=np.mean(dx[-2:]);early=np.mean(dx[2:4])
    slow=(late<.75*early and early-late>.08) or (dx[-1]<dx[-2]<dx[-3] and dx[-1]<.7*max(dx[2:]) and max(dx[2:])-dx[-1]>.08)
    support=.5*(r[600:-1]+r[601:]).mean()
    close(support,record['support'])
    pred=record['pred_support']
    tests.update(tilt=max(abs(rot))<=12.,upright=min(cols['up_cos'])>0,side=side<=2. and not slide,
            mean_support=.8<support<1.2 and .8<pred<1.2,balance_valid=abs(support-pred)<=.05,
            steady=not slow,net=(net>0 and min(dx[2:])>0))
    assert all(record['checks'][k]==q for k,q in tests.items())
    remaining=set(record['checks'])-set(tests)
    assert all(record['checks'][k] for k in remaining)
    failed={k for k,x in tests.items() if not x}
    category='HOLD' if failed&{'preload_settled','balance_valid'} else ('CANDIDATE' if not failed else ('PERFORMANCE_ONLY' if failed<={'net','steady'} else 'REPAIR_ONLY'))
    assert failed==set(record['failed']) and category==record['route'] and record['eligible']==(not failed)
    assert record['fixture_id']==obj('configuration/policy.json')['fixture_id']
    assert record['policy_id']==obj('configuration/policy.json')['id']
    return dict(name=n,route=category,X300=x[300],X1200=x[-1],S6=net,cycle_sum=dx.sum(),backtrack=back.sum(),
          signed_tilt=rot[abs(rot).argmax()],side=side,peak=peak,peak_time=record['peak_ms'],
          rise=max(rise[d]),high_transfer=max(span[d]),weak_samples=int(weak[d].sum()),losses=record['zero_n'],
          support_residual=support-pred,max_dx_error=max(abs(dx-np.array(record['dx']))))
def lineage(ch):
    line=obj(f'lineage/{ch}.json');parent=line['root'];accepted=[];radius=1.
    assert line['chain']==ch.split('_')[0]
    if line.get('protocol_change'):
        assert line['protocol_change']==sha('redirect.json')
        change=obj('redirect.json')[line['chain']]
        radius=change['initial_radius']
        assert change['new']==parent
        close(line['max_radius'],change['max_radius'])
    for n in line['history']:
        p=plan(n)
        if n in line['skip']:continue
        assert p['chain']==line['chain'] and n[0]==parent[0]
        if p['role']!='trial':continue
        assert p['parent']==parent
        a=v(parent);b=v(n);d=obj(f'decisions/{n}.json');q=p['analysis']
        close(radius,d['radius']);close(q['prediction'],d['predicted'])
        close(b['S6_mm']-a['S6_mm'],d['actual_S6_change'])
        if q['mode']=='advance':
            gain=(b['S6_mm']-a['S6_mm'])/6;eps0=.003
        elif q['mode']=='repair':
            def worst(xx):return max([0.]+[xx['soft'][k]+np.log({'tilt':1201,'upright':1201,
                'side_exc':901,'impact_peak':901,'impact_rise':901,'prolonged_unloading':901,
                'loaded_transfer':901,'flight':901}.get(k,1))/120 for k in q['targets']])
            gain=worst(a)-worst(b);eps0=1e-5
        else:gain=a['soft'][line['focus']]-b['soft'][line['focus']];eps0=1e-5
        close(gain,d['observed']);close(gain/q['prediction'],d['rho'])
        close(max(eps0,q['repeat_error']*5,q['map_error']*2),d['eps'])
        assert d['accepted']==(not d['issues'])
        if d['accepted']:
            assert min(gain,q['prediction'])>d['eps'] and d['rho']>=.10
            assert not (set(b['active'])-set(a['active']))
            if q['mode']=='advance':assert b['eligible'] and a['eligible']
            if q['mode']=='repair':
                assert d['raw_improvement']>0
                assert all(b['raw'][k]<=a['raw'][k] for k in b['active'])
            if line.get('joint') and q['mode']=='repair':
                key=line['focus']
                close((a['soft'][key]-b['soft'][key])/q['prevent_drop'],d['prevent_rho'])
                assert d['prevent_rho']>=.1 and b['raw'][key]<a['raw'][key] and b['S6_mm']>a['S6_mm']
            parent=n;accepted.append(n)
        radius=d['next_radius']
    assert accepted==line['accepted'] and parent==line['parent']
    close(radius,line['radius'])
def main():
    assert __debug__
    ordered=['B0','C0','D0','N0','G0','R0','H0']
    jobs=sorted([plan(p.stem) for p in (S/'plans').glob('*.json')],key=lambda p:p['time_epoch'])
    names=ordered+[p['name'] for p in jobs if (S/'children'/p['name']/'audit.json').exists()]
    assert len(jobs)<=obj('budget.json')['max_launches']
    assert len(set(v(n)['log_sha'] for n in names))==len(names)
    keys=[v(n)['key'] for n in ordered]
    for p in jobs:
        if p['role']=='repeat':
            assert p['key'] in keys and p['key']==plan(p['analysis']['reference'])['key']
        else:
            assert p['key'] not in keys;keys.append(p['key'])
    data=[check(n) for n in names]
    for ch in 'PS':lineage(ch)
    if (S/'lineage/P_G0.json').exists():lineage('P_G0')
    if (S/'attribution.json').exists():
        a=obj('attribution.json')
        b,c,d,e=[v(a['corners'][k]['name']) for k in ('00','10','01','11')]
        assert b['sha_table']==d['sha_table'] and c['sha_table']==e['sha_table']
        assert b['angles_deg']==c['angles_deg'] and d['angles_deg']==e['angles_deg']
        u=a['effects']
        close(c['S6_mm']-b['S6_mm'],u['shape_at_old_angles_mm'])
        close(d['S6_mm']-b['S6_mm'],u['angle_at_old_shape_mm'])
        close(e['S6_mm']-c['S6_mm']-d['S6_mm']+b['S6_mm'],u['interaction_mm'])
    if '--write' in sys.argv:
        with (S/'verification.csv').open('w',encoding='utf8',newline='') as f:
            w=csv.DictWriter(f,fieldnames=list(data[0]),lineterminator='\n');w.writeheader();w.writerows(data)
    print('PASS',len(names),'records;',len(data)*1201,'frames;',len(data)*6,'cycles; max absolute cycle error',max(r['max_dx_error'] for r in data))
if __name__=='__main__':main()
