"""No COMSOL process. Check ledger, independent reference and replay frozen decisions."""
import csv,math
from native import *
from search import CFG,KS,zero,design,project,direction,radius,shift,update
from geometry import V0,X0,reference
def table():
    tab={r['slot_id']:r for r in entries() if r['forward']}
    for path in (OUT/'aliases').glob('*.json'):
        item=read(path);r=tab[item['alias']]
        assert r['input_sha']==item['input_sha']
        tab[item['slot_id']]=dict(r,slot_id=item['slot_id'],alias=item['alias'])
    return tab
def audit_parts(d):
    # Independent dense quadrature and geometric centroid, no use of mesh weights.
    x=np.linspace(-1.,1.,4001)
    m=[];total=0.
    for i,L in enumerate(d['L']):
        r=np.r_[-L/2,x,L/2]
        h=(2/(1+.08*d['z'][3]))*(1+.2*d['z'][4]*np.where(abs(r)<=1,1-9*r*r+15*r**4-7*r**6,0))
        v=3*np.trapezoid(h,r)
        assert abs(v-d['V'][i])<1e-7
        assert abs(3*np.trapezoid(h*(r+d['x'][i]),r)/v-d['x'][i])<1e-9
        t=math.radians(d['n'][i]*15)
        m.append([v*61900e-9*math.cos(t),v*61900e-9*math.sin(t)])
        total+=v
    assert np.isclose(total,96) and abs(sum(d['L'])-16*d['a'])<1e-10
    assert np.allclose(m,reference(d)['moment'],rtol=1e-8,atol=1e-13)
    assert np.allclose(np.cumsum(np.array(d['gaps'][:-1])+d['L'])-np.array(d['L'])/2,d['x'])
    assert abs(sum(d['gaps'])+sum(d['L'])-24)<1e-9
def audit():
    tab=table()
    rows=entries()
    assert len(set(r['attempt_id'] for r in rows))==len(rows)
    assert sum(r['forward'] for r in rows)<=100 and sum(r.get('recovery',False) for r in rows)<=1 and spent()<=LIMIT
    assert all(r['state']!='started' for r in rows)
    for r in rows:
        assert hashobj({k:v for k,v in r.items() if k!='receipt_sha'})==r['receipt_sha']
    n=0
    for key,r in tab.items():
        d=r['spec']['design'];audit_parts(d)
        assert r['input_sha']==prepare(r['spec'])[1]['input_sha']
        if r.get('trace'):
            file=OUT/'traces'/r['trace']
            if file.exists():assert digest(file)==r['trace_sha']
            else:file=OUT/'compressed'/r['trace']
            with np.load(file) as a:
                cm=a['cm']
                if 'field' in a and not r['spec']['strip']:
                    pos=a['nodes'][a['ids9']]
                    # Compare COMSOL integral to a second reconstruction through edge/midpoint weights.
                    _,w=integrate(d,build(d,r['spec']['fine']))
                    com=(a['nodes'].T@w+np.einsum('tnj,n->jt',a['field'][:,:,:2],w).T)/w.sum()
                    assert np.max(abs(cm-com))<.0001
                if 'S_raw' in r:
                    dx=np.diff(cm[240:,0])
                    assert len(cm)==481 and np.allclose([sum(dx)/4,sum(dx[dx>0])/4,-sum(dx[dx<0])/4],
                        [r['S_raw'],r['P'],r['R']],atol=1e-10,rtol=0)
                    assert abs((r['P']-r['R'])-r['S_raw'])<1e-10
                    if r['state']=='ok':assert r['S']==r['S_raw']
                    else:assert r['S'] is None
                    n+=1
    C=[zero(k) for k in KS]
    history=[]
    for f in sorted((OUT/'rounds').glob('*.json')):
        h=read(f);label=h['label'];hist={}
        assert h['before']==C
        for key,v in h['inputs'].items():
            k=int(key[-2]);sign=1 if key[-1]=='p' else -1
            d=design(shift(C[k-1],label,sign*h['c']))
            assert prepare(job(d))[1]['input_sha']==v==tab[key]['input_sha']
            hist[key[-3:]]=tab[key].get('S')
        assert hist==h['scores']
        C,info=update(C,label,h['c'],hist,h['epsilon'],h['nextg'])
        assert C==h['after'] and info==h['details']
        for k in KS:
            if h['valid']:
                D=hist[f'K{k}p']-hist[f'K{k}m']
                assert abs(D-info[k-1]['D'])<1e-15
                before=h['before'][k-1]
                if label[0]=='A':
                    assert C[k-1]['b']==before['b']
                    r=radius(label)
                    jump=0 if abs(D)<=h['epsilon'] else int(np.sign(D))*min(r,max(1,math.ceil(r*abs(D)/.1)))
                    assert C[k-1]['n']==((np.array(before['n'])+jump*direction(k,label))%24).tolist()
                else:
                    assert C[k-1]['n']==before['n']
                    delta=D/(.2*h['c'])*(.08/(1+(int(label[1])-1)/4)**.602)
                    step=np.clip(delta,-np.repeat([.16,.24,.20,.25],[5,k,k,k-1]),np.repeat([.16,.24,.20,.25],[5,k,k,k-1]))
                    assert np.allclose(C[k-1]['b'],np.array(before['b'])+step*direction(k,label)*info[k-1]['alpha'])
        history.append(h)
    if (OUT/'centers.json').exists():
        final=read(OUT/'centers.json')
        assert C==final['routes'] and hashobj(history)==final['history_sha']
    if (OUT/'tooling.json').exists():
        p=read(OUT/'tooling.json')
        assert hashobj(p)==hashobj(project(C)[0])
        for s in p['plans']:
            d=s['after'];audit_parts(d);N=p['N']
            assert 148<=N<=172 and N%4==0 and np.allclose(np.array(d['L'])*10,np.rint(np.array(d['L'])*10))
            assert abs(sum(d['L'])-N*.1)<1e-10
            for key,fac in [('x',10),('y',20)]:
                assert np.allclose(np.array(d[key])*fac,np.rint(np.array(d[key])*fac))
            assert min(d['V'])>=18-1e-9
        for key,h in p['inputs'].items():
            if key in tab:assert h==tab[key]['input_sha']
    if (OUT/'contrasts.csv').exists():
        with (OUT/'contrasts.csv').open(encoding='utf-8-sig',newline='') as f:
            for item in csv.DictReader(f):
                for suf,field in [('','d0'),('-half','dt'),('-fine','dh')]:
                    if not item[field]:continue
                    assert abs(float(item[field])-(tab[item['left']+suf]['S']-tab[item['right']+suf]['S']))<1e-10
    result=dict(ok=True,trajectories=n,rounds_checked=len(history),attempts=len(rows),
                starts=sum(r['forward'] for r in rows),seconds=spent(),aliases=sum('alias' in r for r in tab.values()))
    print(dump(result))
    return result
if __name__=='__main__':
    with Exclusive():put(OUT/'audit.json',audit())
