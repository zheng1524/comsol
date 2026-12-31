"""Job orchestration with independent result audit and restart from named run records."""
from observe18 import *
from morph18 import propose,keep,reconstruct,design,measure,freeze_patch,DES,unit
from concurrent.futures import ThreadPoolExecutor
import threading,traceback
RULE=read(BASE/'protocol.json')
PLAN=OUT/'plans';PLAN.mkdir(exist_ok=True)
LIM=RULE['limits']
HOLD=threading.Lock()
Z0=np.zeros(5)
def status(text,**kv):
    print(stamp(),text,kv,flush=True)
    put(TMP/'state.json',dict(time=stamp(),text=text,**kv))
def once(path,data):
    if path.exists():return read(path)
    put(path,data);return read(path)
def rec(n):return read(MET/(n+'.json'))
def complete(n):return (MET/(n+'.json')).is_file()
def done(n):return (JOB/n/'exit.json').exists()
def healthy(r):return r.get('solved') and not r['fail']
def solution(n):
    item=read(INDEX/(n+'.json'))['spec']
    if (DES/(n+'.json')).exists():return design(n)
    if (DES/(n+'_source.json')).exists():return design(read(DES/(n+'_source.json'))['source'])
    return historic(item['root'])
def point(n,src,rig,level='L',cores=4):
    if complete(n):return rec(n)
    if not done(n):
        if not (JOB/n/'reserved.json').exists():
            with HOLD:
                launched=[p for p in INDEX.glob('*.json') if (JOB/p.stem/'reserved.json').exists()]
                charged=sum(read(p)['spec']['level']==level for p in launched)
                if level=='L':charged+=LIM.get('interrupted',0)
                if LIM.get('centerline'):
                    assert rig['z']==0 and rig['T']==read(BASE/'axis18.json')['T']
                    if level=='L' and src not in ('A','F'):
                        branch=sum(read(PLAN/p.name)['role'] in ('derivative','control','joint') for p in launched)
                        if branch>=LIM['shape_low']:raise RuntimeError('Shape budget exhausted')
                if charged>=LIM['low' if level=='L' else 'high']:
                    raise RuntimeError('Campaign cap reached for '+level)
                if src in ('A','F'):
                    root=src;pose,a=historic(root)
                else:
                    root=read(DES/(src+'.json'))['root'];pose,a=design(src)
                    if n!=src:put(DES/(n+'_source.json'),dict(source=src))
                bind(level,n,root,pose,a,rig,cores)
                if src not in ('A','F'):pack(JOB/n/'surface.npz',points=sh.edge(a[0]))
            while True:
                mem=psutil.virtual_memory().available
                if shutil.disk_usage(BASE).free<620*2**20:raise RuntimeError('insufficient local disk')
                if mem>=590*2**20 or not any(running(v.parent) for v in JOB.glob('*/worker.json')):break
                time.sleep(12)
        issue(n)
    result=audit(n)
    archive(n)
    return result
def archive(n):
    # Preserve only our own newly created bulky native outputs outside the git disk.
    import tempfile
    w=JOB/n;f=w/'job_Robot.mph'
    if not f.is_file() or not done(n) or not complete(n):return
    dest=Path(tempfile.gettempdir()).resolve()/'MAG018-native-cache'/n
    if dest.drive==BASE.drive or shutil.disk_usage(dest.anchor).free<2.5e9:return
    dest.mkdir(exist_ok=True,parents=True)
    if f.resolve().parent!=w.resolve() or (dest/f.name).exists():return
    orig=sha(f)
    shutil.copyfile(f,dest/f.name)
    if sha(dest/f.name)==orig:
        put(w/'native_archive.json',dict(path=str(dest/f.name),sha=orig))
        f.unlink()
def multi(items):
    if not items:return []
    assert len(set(q[0] for q in items))==len(items)
    with ThreadPoolExecutor(max_workers=LIM['parallel']) as pool:
        return list(pool.map(lambda args:point(*args),items))
def utility(m):
    if not healthy(m):return -1e6
    s=m['score']
    x,z=s['bx'],abs(s['bz'])
    if x<=.015 or s['X']<=0 or s['heading_max']>15 or abs(s['yaw_delta'])>10 or s['n_positive']!=s['periods']:return -1e5
    return float((min(x,1.)**.4)*((min(z,1.)+.002)**.6)*(.35+min(1,s['effZ']*3))*
       (1 if s['nZ']==s['periods'] else .45)/(1+s['heading_max']/12+max(m['peak']-3,0)/5))
def hasboth(r):
    if utility(r)<=0:return False
    s=r['score']
    return s['bx']>=.04 and abs(s['bz'])>=.008 and s['effZ']>=.025 and s['nZ']==s['periods'] and s['Z']*s['bz']>0
def fieldset(specs):
    jobs=[]
    for n,root,h,x,z,T in specs:
        rig=placement(h,x,z,T)
        once(PLAN/(n+'.json'),dict(name=n,root=root,role='field',rig=rig))
        jobs.append((n,root,rig))
    return multi(jobs)
def refine(checks):
    """Continue the original screen in the measured 120 ms transition region."""
    a=RULE['followup']
    status('field_refine',ids=[i[0] for i in a])
    batch=fieldset(a)
    deliver('field')
    # H14 had a larger peak than L14. Use this *one pair* only as a tie-breaker,
    # never as validation. The original 9 W limit applies to each actual solve.
    guide=9*rec('L14')['peak']/rec('H14')['peak']
    def eligible(m):
        return utility(m)>0 and m['score']['nX']==2 and m['score']['angle_error']<=12
    def strong(m):return eligible(m) and hasboth(m)
    extra=OUT/'refinement.json'
    if extra.exists() or not any(strong(m) and m['peak']<=guide for m in batch):
        eligible0=[m for m in batch if eligible(m)]
        valid0=[m for m in batch if m.get('solved')]
        if eligible0:
            anchor=min(eligible0,key=lambda m:abs(m['peak']-guide))
            h=anchor['rig']['h']
            more=[['L20','A',h,50,-3,120],['L21','A',h+1 if anchor['peak']>guide else h,50,3,120]]
        elif any(healthy(m) for m in batch):
            # Move one mm back toward the advancing L14, then try a small Z shift.
            more=[['L20','A',79,50,0,120],['L21','A',79,50,-3,120]]
        else:
            more=[['L20','A',82,50,0,120],['L21','A',82,50,-3,120]]
        a2=once(extra,dict(guide=guide,inputs=more,reason='No strong candidate with conservative peak headroom.'))['inputs']
        status('field_refine',ids=[i[0] for i in a2])
        batch+=fieldset(a2)
        deliver('field')
    cand=[m for m in batch if eligible(m)]
    if not cand:
        # Allow low-amplitude signals with a positive mean when no steady one qualifies.
        cand=[m for m in batch if utility(m)>0]
    sortkey=lambda m:(strong(m) and m['peak']<=guide,strong(m),m['peak']<=guide,utility(m))
    cand.sort(key=sortkey,reverse=True)
    put(OUT/'refine_rank.json',dict(guide=guide,ordered=[m['name'] for m in cand],
        all_cases=[dict(name=m['name'],eligible=eligible(m),strong=strong(m),utility=utility(m)) for m in batch]))
    if not cand:return []
    v=cand[0];hn='H'+v['name'][1:]
    status('high_parent',id=hn,match=v['name'])
    once(PLAN/(hn+'.json'),dict(name=hn,role='parent',match=v['name'],rig=v['rig'],root=v['root']))
    high=point(hn,v['root'],v['rig'],'H',8)
    ok=bool(healthy(high) and high['score']['bx']>.008 and high['score']['X']>0 and high['score']['heading_max']<=15
        and abs(high['score']['yaw_delta'])<=10 and high['score']['angle_error']<=12 and high['score']['nX']==4)
    match=bool(ok and high['score']['bz']*v['score']['bz']>0 and high['score']['nZ']==4 and abs(high['score']['bz'])>=.008)
    item=dict(low=v['name'],high=hn,x=ok,both=match,rank=utility(v),refined=True,
        exploratory=not match,reason=high['fail'])
    checks[:]=[c for c in checks if c['low']!=v['name']]+[item]
    put(OUT/'comparisons.json',checks)
    deliver('parent')
    # The low-fidelity parent has passed the original gate. Freeze its shape
    # for an exploratory paired study even if the high-fidelity test fails.
    # No failed case can count as independent validation in final18.
    return [item]

def choose():
    locked=OUT/'lock.json'
    if locked.exists():return read(locked)
    samples=[]
    previous=OUT/'comparisons.json'
    if previous.exists() and all(complete(n) for n in ('L14','L11','H14','H11')) and not any(healthy(rec(n)) for n in ('H14','H11')):
        checks=[q for q in read(previous) if q['high'] in ('H14','H11') and q.get('fallback')]
        if len(checks)==2:
            ready=refine(checks)
            return freeze_parent(locked,ready,checks)
    for i in range(0,len(RULE['screen']),2):
        status('field',ids=[q[0] for q in RULE['screen'][i:i+2]])
        samples+=fieldset(RULE['screen'][i:i+2])
        deliver('field')
    def shortlist():
        return sorted([v for v in samples if utility(v)>0],key=lambda m:(hasboth(m),utility(m)),reverse=True)
    checks=[];tested=[]
    last=len(RULE['reserve'])//2
    for stage in range(last+1):
        if stage:
            rows0=RULE['reserve'][2*stage-2:2*stage]
            samples+=fieldset(rows0);deliver('field')
        good=shortlist()
        if not good:continue
        if not any(hasboth(v) for v in good) and stage<3:continue
        for item in good:
            if item['name'] in tested:continue
            if len(tested)>=3:break
            if len(tested) and not hasboth(item) and stage<last:break
            if not any(hasboth(v) for v in good) and stage<last and tested:break
            hn='H'+item['name'][1:]
            status('high_parent',id=hn,match=item['name'])
            once(PLAN/(hn+'.json'),dict(name=hn,role='parent',match=item['name'],rig=item['rig'],root=item['root']))
            high=point(hn,item['root'],item['rig'],'H',8)
            tested.append(item['name'])
            ok=healthy(high) and high['score']['bx']>.008 and high['score']['X']>0 and high['score']['heading_max']<=15 and abs(high['score']['yaw_delta'])<=10
            match=bool(ok and item['score']['bz']*high['score']['bz']>0)
            checks.append(dict(low=item['name'],high=hn,x=bool(ok),both=match,rank=utility(item)))
            put(OUT/'comparisons.json',checks)
            deliver('parent')
            if match:break
            if stage<last:break
        if any(q['both'] for q in checks) or len(tested)>=3:break
    ready=[q for q in checks if q['both']] or [q for q in checks if q['x']]
    if not ready:
        # A stable comparison still supports a low-only exploratory split. Report any transfer failure.
        ready=[q for q in checks if healthy(rec(q['high']))]
    if not ready:
        ready=[q for q in checks if rec(q['high']).get('solved')]
    if not ready and checks:
        # Failed full references cannot be used as evidence. Retain the actual
        # failed attempt and the low-only branch, explicitly marked as exploratory.
        ready=checks
    if not ready:
        # Sign or stability may fail to transfer on the coarse mesh. Check the most
        # forward nonballistic coarse candidates on the full mesh before giving up.
        fallback=sorted([t for t in samples if t.get('solved') and not set(t['fail'])-{'impact','flight'}
            and t['score']['heading_max']<20 and t['score']['bx']>0 and t['score']['X']>0 and t['peak']<14],
            key=lambda t:t['score']['bx']/(1+t['score']['heading_max']),reverse=True)
        for m in fallback[:2]:
            hn='H'+m['name'][1:]
            once(PLAN/(hn+'.json'),dict(name=hn,role='parent',match=m['name'],rig=m['rig'],root=m['root']))
            high=point(hn,m['root'],m['rig'],'H',8)
            ok=healthy(high) and high['score']['bx']>0 and high['score']['X']>0
            item=dict(low=m['name'],high=hn,x=bool(ok),both=False,rank=utility(m),fallback=True)
            checks.append(item)
            put(OUT/'comparisons.json',checks)
            deliver('parent')
            if ok:ready=[item];break
    if not ready and len(checks)==2 and 'followup' in RULE:ready=refine(checks)
    return freeze_parent(locked,ready,checks)
def freeze_parent(locked,ready,checks):
    if not ready:raise RuntimeError('No eligible forward parent after screen and bounded refinement.')
    best=max(ready,key=lambda q:q['rank'])
    lo=rec(best['low']);root=lo['root']
    sign=1 if lo['score']['bz']>=0 else -1
    p,a=historic(root)
    return once(locked,dict(base=best['low'],ref=best['high'],root=root,rig=lo['rig'],sign=sign,transfer=best,decision=stamp(),
        paired=checks,source=[hasharray(x) for x in a],pose=p,mu=.52,budgets=LIM,score='mean signed stride in PCB frame'))

def vector(m,sign):
    s=m['score']
    return np.array([s['bx'],sign*s['bz'],s['X'],sign*s['Z']])
def inputs(opt,n,q,dx,role,parent,branch='',**detail):
    plan=PLAN/(n+'.json')
    if plan.exists():return read(plan)
    geom=None
    for shrink in (1.,.7,.49,.343):
        geom=propose(opt['root'],q,dx*shrink)
        if geom is None:break
        pose,fields=reconstruct(opt['root'],geom['q'])
        try:
            # Confirm the common background in both solvers before releasing a shape.
            for level in 'LH':meshdata(opt['root'],level,pose,fields)
            geom['step_fraction']*=shrink
            break
        except (ValueError,AssertionError) as e:
            print('rescale',n,level,str(e)[:105],flush=True)
            geom=None
    if geom is None:return None
    keep(n,geom)
    return once(plan,dict(name=n,parent=parent,branch=branch,role=role,q=geom['q'],step=geom['step'],
        step_fraction=geom['step_fraction'],step_rms=geom['delta']['rms_um'],total_rms=geom['total']['rms_um'],
        total_peak=geom['total']['peak_um'],moved=geom['delta']['moved_mm3'],**detail))
def local_jac(opt):
    path=OUT/'gradient.json'
    if path.exists():return np.array(read(path)['matrix'],float)
    base=rec(opt['base']);y0=vector(base,opt['sign'])
    A=[];B=[];detail=[]
    status('gradients',parent=base['name'])
    for j in range(5):
        plans=[]
        for s in (1,-1):
            n='J'+str(j+1)+('p' if s>0 else 'm')
            rec0=inputs(opt,n,Z0,s*8.*np.eye(5)[j],'derivative',base['name'])
            if rec0:plans.append(rec0)
        samples=multi([(q['name'],q['name'],opt['rig']) for q in plans])
        both=[(v,t) for v,t in zip(samples,plans) if healthy(v)]
        if not both and 'impact' in base['fail'] and opt['transfer'].get('fallback'):
            # Only to estimate a rescue direction. Never bypass the candidate impact filter.
            both=[(v,t) for v,t in zip(samples,plans) if v.get('solved') and set(v['fail'])<=set(['impact']) and v['peak']<14]
        if len(both)==2:
            (v,t),(w,u)=both
            dv=vector(v,opt['sign'])-vector(w,opt['sign']);dq=np.subtract(t['q'],u['q'])
            slope1=(vector(v,opt['sign'])-y0)/t['q'][j];slope2=(vector(w,opt['sign'])-y0)/u['q'][j]
            detail.append(dict(j=j,kind='central',sides=[t['name'],u['name']],positive=slope1,negative=slope2,
                nonlinearity=np.linalg.norm(slope1-slope2)/max(np.linalg.norm((slope1+slope2)/2),1e-12)))
        elif both:
            v,t=both[0];dv=vector(v,opt['sign'])-y0;dq=t['q']
            detail.append(dict(j=j,kind='one-sided',sides=[t['name']]))
        else:continue
        A.append(dq);B.append(dv)
        put(OUT/'derivatives.json',detail)
    if len(A)<2:raise RuntimeError('Too few feasible gradient directions')
    g=np.linalg.lstsq(np.array(A),np.array(B),rcond=1.e-7)[0].T
    cos=float(unit(g[0])@unit(g[1]))
    put(path,dict(matrix=g,angle=np.degrees(np.arccos(np.clip(cos,-1,1))),cos=cos,norms=np.linalg.norm(g,axis=1),directions=detail,
         units='mm per driven period per micrometre on RMS-whitened chart',rows=['PCB X','signed PCB Z','world X','signed world Z'],
         columns=['fore-aft shell','lateral shell','twisted shell','opposing core X','opposing core Z']))
    deliver('gradients')
    return g
def direction(J,y,k,r,pull):
    # Select target by permutation. Move the nuisance component toward zero explicitly.
    h=1-k
    g=J[k];u=unit(J[h])
    tangent=g-(g@u)*u
    if np.linalg.norm(tangent)<1e-11:tangent=g
    # Reserve a fraction of the radius for reduction. If the response is locally
    # aligned, cap the correction before losing the whole predicted primary gain.
    along=np.clip(-y[h]/np.linalg.norm(J[h]),-r*pull,r*pull)
    for _ in range(10):
        dx=(max(0.,r*r-along*along)**.5)*unit(tangent)+along*u
        if g@dx>=.025*r*np.linalg.norm(g):return dx
        along*=.57
    return dx
def trialplan(opt,n,branch,parent,J,q,y,r,pull,role='joint',mult=1.):
    k='AB'.index(branch)
    d=r*unit(J[k]) if role=='control' else direction(J,y,k,r,pull)
    p=inputs(opt,n,q,d*mult,role,parent,branch,J=J,baseline=y,radius=r,pull=pull,
        multiplier=mult,cos=float(unit(J[0])@unit(J[1])))
    return p
def compare(opt,p,m):
    k='AB'.index(p['branch']);h=1-k
    g=np.array(p['J']);base=np.array(p['baseline'])
    expected=g@p['step'];target=base+expected
    # Dimensionless balance in response per unit physical step.
    weight=float(np.clip(np.linalg.norm(g[k])/max(np.linalg.norm(g[h]),1e-9),.2,5.))
    def gain(y):return y[k]-base[k]+weight*(abs(base[h])-abs(y[h]))
    pred=gain(target)
    out=dict(name=p['name'],role=p['role'],branch=p['branch'],parent=p['parent'],step_rms=p['step_rms'],
        multiplier=p['multiplier'],radius=p['radius'],expected=expected,predicted=pred,weight=weight,
        eligible=False,reason=m.get('fail',[]),accepted=False)
    if not m.get('solved'):return out
    y=vector(m,opt['sign'])
    actual=gain(y)
    eta=actual/pred if pred>1.e-9 else -999.
    delta=y-base;tol=.0002
    residual=abs(y[h])
    suppressed=abs(base[h])-residual
    s=m['score']
    tests=dict(physical=not m['fail'],heading=s['heading_max']<=15 and abs(s['yaw_delta'])<=10 and s['angle_error']<=12,
        consistent=s['n_positive']==s['periods'],gain=delta[k]>tol,reduce=suppressed>tol or (residual<.003 and suppressed>=-tol),
        real_gain=delta[2+k]>-tol,avoid_reverse=y[0]>=-.003 and y[2]>=-.005,trust=eta>=.10,
        lateral=(k==0 or (y[1]>0 and s['nZ']==s['periods'] and y[3]>0)))
    if opt.get('budgets',{}).get('centerline'):
        # If only a reverse baseline was found, allow gradual recovery toward
        # +X. Never increase backward displacement or call it forward motion.
        tests['avoid_reverse']=y[0]>=min(-.003,base[0]) and y[2]>=min(-.005,base[2])
        if k==0 and base[0]>0:
            tests['forward_cycles']=all(c[0]>0 and c[2]>0 for c in s['cycles'])
    out.update(actual=actual,delta=delta,observed=y,rho=eta,suppression=suppressed,eligible=all(tests.values()),
        reason=[f for f,flag in tests.items() if not flag])
    return out
def branch_state(o,J,b):
    return dict(branch=b,parent=o['base'],q=Z0,J=J,radius=LIM['radius_um'],pull=.62,iteration=0,accepted=[],visits=[],done=False)
def step_plans(o,state):
    b=state['branch'];j=state['iteration']+1
    p=state['parent'];y=vector(rec(p),o['sign']);q=np.array(state['q']);J=np.array(state['J'])
    def one(k,m=1.,role='joint'):
        return trialplan(o,k,b,p,J,q,y,state['radius'],state['pull'],role,m)
    if j==1:
        # Control stays independent. The three corrected points lie on one ray (same anchor).
        ps=[one(b+'00c',role='control'),one(b+'01h',.5),one(b+'01'),one(b+'01d',2.)]
    else:ps=[one(b+f'{j:02d}')]
    return [z for z in ps if z]
def advance(o,state,ps):
    j=state['iteration']+1
    k='AB'.index(state['branch'])
    vals=[compare(o,p,rec(p['name'])) for p in ps]
    options=[t for t in vals if t['eligible'] and t['role']=='joint']
    picked=max(options,key=lambda t:t['actual']) if options else None
    if picked:picked['accepted']=True
    J=np.array(state['J']);rv=state['radius'];pull=state['pull']
    if picked:best=picked
    else:
        pool=[z for z in vals if z['role']=='joint' and 'actual' in z and healthy(rec(z['name']))]
        best=max(pool,key=lambda t:t['actual']) if pool else None
    # Broyden update only from a measured, physically admissible secant.
    if best:
        item=next(p for p in ps if p['name']==best['name'])
        dx=np.array(item['step'])
        J=J.astype(float)
        J+=np.outer(np.array(best['delta'])-J@dx,dx)/float(dx@dx)
    state['J']=J
    if picked:
        n=picked['name']
        state['parent']=n;state['q']=read(DES/(n+'.json'))['q'];state['accepted'].append(n)
        rv=float(np.clip(picked['step_rms']*(1.4 if picked['rho']>.70 else (.65 if picked['rho']<.25 else 1.)),3.,24.))
        freeze_patch(n)
    else:
        rv=max(1.5,rv*.55)
        if best and 'reduce' in best['reason']:pull=min(.88,pull+.18)
        elif best and 'gain' in best['reason']:pull=max(.22,pull-.16)
    state.update(radius=rv,pull=pull,iteration=j)
    state['visits'].append(vals)
    # Both branches have the same number of trials. Reserve ten perturbations
    # and four first-round candidates per branch, staying inside the global cap.
    fields=sum(read(f)['role']=='field' for f in PLAN.glob('*.json'))
    max_rounds=min(LIM['attempts_per_branch'],1+(LIM['low']-fields-10-8)//2)
    if LIM.get('centerline'):
        max_rounds=min(LIM['attempts_per_branch'],1+(LIM['shape_low']-10-8)//2)
    state['max_rounds']=max_rounds
    state['done']=len(state['accepted'])>=LIM['target_updates'] or j>=max_rounds or not ps
    put(OUT/('branch_'+state['branch']+'.json'),state)
    return state
def optimize(o,J):
    def get(b):
        path=OUT/('branch_'+b+'.json')
        return read(path) if path.exists() else branch_state(o,J,b)
    states=[get(b) for b in 'AB']
    while not all(s['done'] for s in states):
        plans=[[] if s['done'] else step_plans(o,s) for s in states]
        status('updates',trials=[[p['name'] for p in z] for z in plans])
        jobs=[]
        for j in range(max(map(len,plans))):
            for z in plans:
                if j<len(z):jobs.append((z[j]['name'],z[j]['name'],o['rig']))
        multi(jobs)
        for s,z in zip(states,plans):
            if not s['done']:advance(o,s,z)
        deliver('branch')
    # Save raw endpoint names even when no trust step succeeded.
    endpoints={}
    for s in states:
        n=s['parent'];b=s['branch'];accepted=bool(s['accepted'])
        if not accepted:
            pool=[x for vs in s['visits'] for x in vs if 'actual' in x and x['role']=='joint' and healthy(rec(x['name']))]
            if pool:n=max(pool,key=lambda v:v['actual'])['name']
        endpoints[b]=dict(name=n,accepted=accepted,high='H'+b if n!=o['base'] else o['ref'])
        if n!=o['base']:freeze_patch(n)
    put(OUT/'endpoints.json',endpoints)
    deliver('branch')
    for b,t in endpoints.items():
        if t['name']==o['base']:continue
        n=t['high']
        once(PLAN/(n+'.json'),dict(name=n,role='endpoint',branch=b,match=t['name'],rig=o['rig'],root=o['root']))
        status('high_endpoint',branch=b,design=t['name'])
        point(n,t['name'],o['rig'],'H',8)
        deliver('validation')
    return endpoints

def deliver(stage):
    status('report',stage=stage)
    for task in [[sys.executable,'-B','report18.py',stage],
                 ['pwsh','-NoProfile','-File',str(BASE/'publish18.ps1'),'-Stage',stage]]:
        try:
            run=sp.run(task,cwd=BASE,capture_output=True,timeout=600,creationflags=sp.CREATE_NO_WINDOW)
            with (TMP/'delivery.log').open('ab') as f:
                f.write(('\n'+stamp()+' '+stage+' '+str(run.returncode)+'\n').encode()+run.stdout+run.stderr)
            if run.returncode:
                print('delivery warning',task[0],stage,flush=True);return False
        except Exception as e:
            print('delivery error',stage,type(e).__name__,flush=True)
            return False
    return True
def run():
    assert __debug__ and os.name=='nt'
    if (BASE/'axis18.json').exists() and read(BASE/'axis18.json').get('mode')=='centerline':
        from axis18 import run as run_axis
        return run_axis()
    if (BASE/'distance18.json').exists() and read(BASE/'distance18.json').get('mode')=='working_height':
        from height18 import run_height
        return run_height()
    import msvcrt
    with (TMP/'controller.lock').open('a+b') as f:
        f.seek(0);msvcrt.locking(f.fileno(),msvcrt.LK_NBLCK,1)
        try:
            put(TMP/'controller.json',dict(pid=os.getpid(),time=stamp()))
            o=choose()
            status('freeze',base=o['base'],high=o['ref'])
            jac=local_jac(o)
            optimize(o,jac)
            deliver('final')
            status('finished')
        except Exception as e:
            traceback.print_exc();status('inspection_required',issue=type(e).__name__,reason=str(e)[:170])
            put(TMP/'error.json',dict(time=stamp(),issue=type(e).__name__,reason=str(e)[:170]))
            try:deliver('review')
            except Exception:pass
            status('inspection_required',issue=type(e).__name__,reason=str(e)[:170])
            raise
if __name__=='__main__':run()
