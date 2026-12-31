"""One bounded COMSOL-only pilot. Each dispatch and decision is restartable."""
from motion19 import *
from shape19 import test_shape
from scipy.optimize import minimize
from scipy.linalg import hadamard
import concurrent.futures as cf, subprocess, traceback, shutil
OPTIONS=OUT/'choices';OPTIONS.mkdir(exist_ok=True)
LIMIT={'short':8,'extended':16,'high':3}

def note(stage,**kw):
    z=dict(time=stamp(),stage=stage,**kw)
    put(TMP/'state.json',z)
    print(z,flush=True)
def remember(tag,fn):
    f=OPTIONS/(tag+'.json')
    if not f.exists():put(f,fn())
    return read(f)
def ready(n):return (MET/(n+'.json')).exists()
def get(n):return read(MET/(n+'.json'))
def q0(n):return read(PLAN/(n+'.json'))
def eligible(n):
    return ready(n) and get(n)['solved'] and set(get(n)['fail'])<=set(['impact','tilt','flight','vertical'])
def watch(qs):
    pending=[q for q in qs if not ready(q['name'])]
    for q in qs:
        if (PLAN/(q['name']+'.json')).exists():assert q0(q['name'])==q
    if not pending:return
    if shutil.disk_usage(JOB).free<700*1024**2 or shutil.disk_usage(HERE).free<210*1024**2:
        raise RuntimeError('scratch space low; resume after making space')
    assert sum(8 if t['level']=='H' else 4 for t in pending)<=8
    current={p.stem:read(p) for p in PLAN.glob('*.json')}
    current.update({q['name']:q for q in pending})
    for key,limit in LIMIT.items():
        assert sum(('high' if q['level']=='H' else 'extended' if q.get('cycles')==4 else 'short')==key for q in current.values())<=limit
    start=time.time()
    with cf.ThreadPoolExecutor(max_workers=2) as pool:
        jobs={pool.submit(run,q):q['name'] for q in pending}
        while jobs:
            active=[n for n in jobs.values() if batch.running(JOB/n)]
            note('COMSOL',queue=list(jobs.values()),active=active,timeout_warning=time.time()-start>10800)
            done,_=cf.wait(jobs,timeout=60,return_when=cf.FIRST_COMPLETED)
            for f in done:
                n=jobs.pop(f)
                try:
                    r=f.result()
                    if r['solved']:analyse(n)
                except Exception as exc:
                    print(n,repr(exc),flush=True);traceback.print_exc()
                    if not ready(n):
                        put(TMP/(n+'_failed.json'),dict(name=n,err=str(exc)[:250]))
    for q in qs:
        if ready(q['name']) and get(q['name'])['solved']:board(q['name'])
def snapshot(tag):
    note('report',tag=tag)
    try:
        subprocess.run([sys.executable,'-B','report19.py',tag],check=True,cwd=HERE,timeout=300)
        with (TMP/'publication.log').open('ab') as f:
            subprocess.run(['pwsh','-NoProfile','-File',str(HERE/'publish19.ps1'),'-Stage',tag],
                cwd=HERE,stdout=f,stderr=subprocess.STDOUT,check=True,timeout=270)
    except Exception as exc:
        note('delivery_pending',tag=tag,err=str(exc)[:160]);return False
    return True

def stats(n):
    a,_=analyse(n)
    return a[0],a[1]
def merit(n):
    # Dynamic concerns do not veto motion. Penalize only outside the deadbands,
    # and cap the cost. Reverse or nonphysical steps cannot count as task success.
    a,b=stats(n)
    score=.45*min(b['world_x'],b['forward'])+.30*b['min_signed']+.25*min(a['world_x'],a['forward'])
    risk=sum(max(0.,a[k]/v-1) for k,v in [('heading',10),('roll',8),('peak',7)])
    penalty=min(.25,.08*risk)+min(.12,.20*max(0.,.25-a['Ex']))
    return dict(name=n,unpenalized=score,penalty=penalty,rank=score-penalty,
                peak=a['peak'],yaw=a['yaw'],roll=a['roll'],late=b['world_x'],min_x=a['min_x'])
def best(ns):
    ranks=[merit(n) for n in ns if eligible(n)]
    if not ranks:raise ValueError('no audited transient to rank')
    return sorted(ranks,key=lambda r:r['rank'],reverse=True)
def variant(parent,n,role,level='L',**kw):
    a=q0(parent)
    if level=='L':kw.setdefault('cycles',4)
    return case(n,a['root'],a['h'],a['x'],a['T'],role,level,**kw)
def adaptive():
    z=[]
    for j,root in enumerate(('B05','B03')):
        subset=[n for n in ['P01','P02','P03','P04','P05','P06'] if ready(n) and q0(n)['root']==root and eligible(n)]
        if subset:
            winner=best(subset)[0]
            r=q0(winner['name'])
            # A good center is tested at a slower cycle. A poor one gets a rearward source.
            x,T=(50,150) if winner['late']>.35 else (22,120)
            h=r['h']
        else:x,T,h=50,150,80
        z.append(case('P0'+str(7+j),root,h,x,T))
    return z
def shortlist():
    ranks=best([f'P0{j}' for j in range(1,9)])
    c=[ranks[0]['name']]
    other=[d['name'] for d in ranks[1:] if q0(d['name'])['root']!=q0(c[0])['root']]
    if other:c.append(other[0])
    elif len(ranks)>1:c.append(ranks[1]['name'])
    return dict(ranks=ranks,names=c)

def response(n):
    a,b=stats(n)
    return np.array([b['forward'],b['left'],b['world_x'],b['world_y'],a['yaw'],
        a['heading'],a['roll'],a['peak'],b['Ex'],a['coverage']/a['steps'],a['good_fraction']])
KEYS=['F','L','X','Y','yaw','heading','roll','impact','eff_x','coverage','duty']
def fit(probes,parent):
    usable=[q for q in probes if eligible(q['name'])]
    ns=[q['name'] for q in usable]
    v=response(parent)
    if not ns:raise ValueError('all geometry probes lack valid time histories')
    A=np.array([q['shape'] for q in usable])
    delta=np.array([response(n)-v for n in ns])
    jac=np.linalg.lstsq(A,delta,rcond=1.e-7)[0].T
    f,b=jac[:2]
    return dict(labels=KEYS,parent=parent,at=v,usable=ns,rank=int(np.linalg.matrix_rank(A)),
        J=jac,cos_XY=f@b/max(1.e-12,np.linalg.norm(f)*np.linalg.norm(b)),
        residual=np.sqrt(np.mean((A@jac.T-delta)**2,axis=0)))
def unit(x):return x/max(np.linalg.norm(x),1.e-10)
def solve(g,role):
    J=np.array(g['J']);v=np.array(g['at'])
    k=1 if role=='B' else 0
    main=.7*J[k]+.3*J[k+2]
    if np.linalg.norm(main)<1.e-8:main=np.eye(4)[k*2]
    raw=unit(main)
    if role=='F':return raw
    def objective(u):
        y=v+J@u
        # A and B swap the desired and suppressed axes. A scan trial S also
        # seeks stable, non-duplicated progress. No penalty for small sway.
        other=1-k
        quiet=max(0,abs(y[other])-.12)/max(.12,abs(v[other]),np.linalg.norm(J[other]))
        cost=.40*quiet**2
        for h,t,w in [(4,8.,.35),(5,12.,.25),(6,8.,.2),(7,7.,.06)]:
            cost+=w*(max(0.,abs(y[h])-t)/max(t,np.linalg.norm(J[h]),abs(v[h])))**2
        cost+=.2*max(0.,.25-y[8])**2 if k==0 else .4*max(0.,-y[0]-.05)**2
        utility=raw@u
        if role=='S':utility+=1.1*(unit(J[9])@u)+.35*(unit(J[10])@u)
        return -utility+cost+.02*(u@u)
    sol=minimize(objective,raw,method='SLSQP',bounds=[(-1,1)]*len(raw),
        constraints=[dict(type='ineq',fun=lambda u:1-u@u),dict(type='ineq',fun=lambda u:raw@u-.6)],
        options={'maxiter':200,'ftol':1e-10})
    return unit(sol.x) if sol.success and np.isfinite(sol.x).all() and raw@sol.x>.59 else raw
def branches(grad,parent):
    proposals=[]
    for role in ('F','A','B','S'):
        direction=solve(grad,role)
        # Match the actual RMS surface change across the three interfaces.
        radius=.78
        for _ in range(7):
            q=(direction*radius).tolist()
            try:geo=test_shape(q0(parent)['root'],q)
            except (ValueError,AssertionError):radius*=.65;continue
            rms=np.sqrt(np.mean(np.square(geo['rms_um'])))
            if rms>85 or geo['peak_um']>520:radius*=.76;continue
            if radius<.999 and rms<63 and _<2:radius=min(1.,radius*68/max(.01,rms));continue
            opts=variant(parent,'T'+role,role,shape=q)
            same=next((u['source'] for u in proposals if np.allclose(u['spec']['shape'],q,rtol=0,atol=1.e-6)),opts['name'])
            proposals.append(dict(role=role,spec=opts,source=same,geometry=geo,
                overall_rms_um=rms,predicted_change=np.array(grad['J'])@q))
            break
    return proposals
def endpoint_specs(parent,designs,grad):
    selected=[]
    for role in ['A','B']:
        d=next((a for a in designs if a['role']==role),None)
        pool=list(grad['usable'])
        if d and eligible(d['source']):pool+=[d['source']]
        if role=='A':
            pool.extend(x['source'] for x in designs if x['role'] in ('F','S') and eligible(x['source']))
        def score(n):
            a,b=stats(n);k=role=='A'
            gain=min(b['forward'],b['world_x']) if k else min(b['left'],b['world_y'])
            other=abs(b['left'] if k else b['forward'])
            return gain-.30*max(0.,other-.12)-min(.22,.012*max(0.,a['heading']-10)+.02*max(0.,a['peak']-7))
        if not pool:continue
        # Keep the direct proposal if competitive. Label a better probe as a fallback.
        pool=list(dict.fromkeys(pool))
        available=[n for n in pool if n not in [i['from_low'] for i in selected]] or pool
        best_n=max(available,key=score)
        pick=d['source'] if d and d['source'] in available and score(d['source'])>=score(best_n)-.03 else best_n
        selected.append(dict(role=role,from_low=pick,direct=bool(d and pick==d['source']),
            all_scores={n:score(n) for n in pool},spec=variant(parent,'H'+role,'endpoint_'+role,'H',shape=q0(pick)['shape'])))
    return selected

def go():
    import msvcrt
    with (TMP/'controller.lock').open('a+b') as f:
        f.seek(0);msvcrt.locking(f.fileno(),msvcrt.LK_NBLCK,1)
        put(TMP/'controller.json',dict(pid=os.getpid(),start=stamp()))
        for pair_index,h in enumerate((68,76,60)):
            qs=[case(f'P{1+2*pair_index+j:02}',n,h,50,120) for j,n in enumerate(['B05','B03'])]
            watch(qs)
        watch(remember('source',adaptive))
        top=remember('shortlist',shortlist)
        watch([variant(n,'W'+str(j),'longer_parent') for j,n in enumerate(top['names'])])
        ranked=remember('parents',lambda:best(['W'+str(j) for j in range(len(top['names']))]))
        parent=ranked[0]['name']
        snapshot('selection')
        watch([variant(parent,'H0','parent','H')])
        baseline=remember('lock',lambda:dict(parent=parent,primary=q0(parent),
            low_merit=merit(parent),reference='H0',reference_merit=merit('H0') if eligible('H0') else None,
            exploratory=True,method='same locked design; mild deviations unpenalized'))
        assert baseline['primary']==q0(parent)
        snapshot('parent')
        probes=[variant(parent,f'G{j}{k}','probe',shape=(sign*.36*q).tolist())
                for j,q in enumerate(hadamard(4)) for sign,k in [(1,'p'),(-1,'m')]]
        for j in range(0,len(probes),2):watch(probes[j:j+2])
        grad=remember('slopes',lambda:fit(probes,parent))
        designs=remember('proposals',lambda:branches(grad,parent))
        snapshot('slopes')
        specs=[r['spec'] for r in designs if r['source']==r['spec']['name']]
        for j in range(0,len(specs),2):watch(specs[j:j+2])
        # Two non-optimized controls. These do not replace the matched-budget angle search in the paper plan.
        pose=seed(q0(parent)['root'])[0]
        other=[153.42841792465111,-22.774715241270883]
        watch([variant(parent,'Mpair','angles_only',angles=other),
               variant(parent,'Mdiff','angles_only',angles=(np.array(pose['angles'])+[15.,-15.]).tolist())])
        endpoint=remember('endpoints',lambda:endpoint_specs(parent,designs,grad))
        snapshot('proposals')
        for item in endpoint:
            watch([item['spec']])
            snapshot('validation')
        good=snapshot('final')
        note('finished' if good else 'finished_delivery_pending',completed=len(list(MET.glob('*.json'))))

if __name__=='__main__':
    try:
        if len(sys.argv)==3 and sys.argv[1]=='--after-first':
            import psutil
            try:
                p=psutil.Process(int(sys.argv[2]))
                if p.name().lower()=='python.exe' and any('engine19.py' in x for x in p.cmdline()):
                    while p.is_running():
                        try:p.wait(timeout=60)
                        except psutil.TimeoutExpired:note('first pair',pid=p.pid,timeout_warning=time.time()-p.create_time()>5400)
            except psutil.NoSuchProcess:pass
        go()
    except Exception as e:
        traceback.print_exc()
        note('inspection_required',reason=str(e)[:200])
        try:snapshot('partial')
        finally:note('inspection_required',reason=str(e)[:200])
        raise
