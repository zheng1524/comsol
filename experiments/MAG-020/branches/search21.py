"""Three local searches. Always compare a measured update with its own parent."""
from read21 import *
from paired20 import fit_pairs,predict
from scipy.optimize import minimize
BR='ABC'
# One unit is about 40 micrometres measured on the three real design interfaces.
SCALE=np.array([.735,.708,.892,.752,.752])
R0=.90
def norm(x):return np.linalg.norm(x)
def unit(x):return x/max(norm(x),1.e-10)
def memo(k,make):
    p=DATA/(k+'.json')
    if not p.exists():put(p,make())
    return read(p)
def slug(v):return tuple(np.round(v,10))
def lookup(q,lv='L'):
    if norm(q)<1e-9:return 'LC' if lv=='L' else 'HC'
    for path in sorted(PLAN.glob('*.json')):
        t=read(path)
        if lv==t['level'] and np.allclose(q,t['shape'],atol=1.e-8,rtol=0):return t['name']
    return None
def probes(tag,parent,dirs,radius):
    p=coords(parent);out=[]
    for i,direction in enumerate(dirs):
        d=unit(np.asarray(direction,float))*SCALE
        for scale in (1.,.70,.46,.29):
            steps=np.round(d*radius*scale,10)
            both=[]
            try:
                for sign,k in [(1,'p'),(-1,'m')]:
                    v=p+steps*sign
                    r=trial(v,p)
                    if r['step']['rms_um']>min(65,48*radius):raise ValueError('surface budget')
                    n=lookup(v) or f'{tag}{i}{k}'
                    both.append(dict(input=plan(n,v,'pair'),geometry=r))
            except (ValueError,AssertionError):continue
            out.append(dict(label=tag+str(i),offset=steps,plus=both[0],minus=both[1]));break
    return dict(parent=parent,radius=radius,pairs=out)
def items(g):
    return [b[k]['input'] for b in g['pairs'] for k in ('plus','minus')]
def model(g):
    p=g['parent']
    def sample(f):
        name=f['input']['name'];v=physical(name)
        if v:assert spec(name)['spec']['rig']==RIG and spec(name)['spec']['level']=='L'
        return dict(name=name,offset=(np.asarray(f['input']['shape'])-coords(p))/SCALE,
                    y=response(name) if v else None,ok=v)
    r=fit_pairs(response(p),{v['label']:(sample(v['plus']),sample(v['minus'])) for v in g['pairs']},FLOOR)
    r.update(keys=KEYS,floors=FLOOR,parent=p,normalized_by=SCALE)
    r['angles']={}
    for i,j in [(0,1),(0,4),(1,6)]:
        a,b=r['models'][i],r['models'][j]
        if a and b:
            # Restrict the diagnostic angle to directions that both responses measured.
            cv=[v for v in r['measured'].values() if v['usable'][i] and v['usable'][j]]
            if not cv:continue
            U=np.array([
                next(np.array(k['offset'])/SCALE for k in g['pairs'] if k['plus']['input']['name']==v['plus']) for v in cv])
            proj=np.linalg.pinv(U)@U
            x=proj@a['g_projected'];y=proj@b['g_projected']
            if min(norm(x),norm(y))>1e-7:r['angles'][KEYS[i]+'_'+KEYS[j]]=dict(
               angle_deg=np.degrees(np.arccos(np.clip(unit(x)@unit(y),-1.,1.))),common_rank=len(cv))
    return r
def common(f,branch):
    # Predict all primary and corrected responses in one jointly measured subspace.
    required={'A':[0,1,2,3],'B':[0,1,2,3,6],'C':[0,2,4]}[branch]
    ids=[key for key,a in f['measured'].items() if all(a['usable'][j] for j in required)]
    return required,ids
def floor_for(n):return 'LC' if spec(n)['spec']['level']=='L' else 'HC'
def benefit(n,branch):
    a=summary(n)['late'];f=summary(n)['full']
    F=.7*a['forward']+.3*a['world_x'];L=.7*a['left']+.3*a['world_y']
    turn=max(0.,f['heading']-5.)
    if branch=='A':return F-.75*max(0.,max(abs(a['left']),abs(a['world_y']))-.12)-.04*turn
    if branch=='B':return L-.18*abs(F)-.05*turn-.12*abs(a['left']-a['world_y'])
    return -a['jitter']-.09*a['tilt']-.03*turn
def admissible(n,par,branch):
    if not physical(n) or not solved(par):return False
    ref=summary(floor_for(n))['late']
    r=summary(n);b=r['late'];f=r['full'];s=summary(par)['late']
    along=min(b['forward'],b['world_x']);base=min(ref['forward'],ref['world_x'])
    if f['heading']>12 or abs(f['yaw'])>10:return False
    if branch=='A':
        return (along>min(s['forward'],s['world_x'])+.008 and f['min_signed']>0 and
              max(abs(b['left']),abs(b['world_y']))<=max(.12,abs(s['left']),abs(s['world_y']))+.025)
    if branch=='B':
        return (b['left']>s['left']+.007 and b['world_y']>s['world_y']+.003 and
           along>=-.15 and max(b['forward'],b['world_x'])<=max(s['forward'],s['world_x'])+.015 and
           min(b['min_x'],b['min_u'])>=-.5 and b['min_net']>=.7)
    return (along>=.90*base and f['min_signed']>0 and b['jitter']<s['jitter']-.004
          and b['tilt']<=1.05*ref['tilt'] and max(abs(b['left']),abs(b['world_y']))<=.30)
def propose(tag,parent,branch,g,f):
    keep,ids=common(f,branch)
    if not ids or not all(f['models'][k] for k in keep):return []
    vec={r['label']:np.asarray(r['offset'])/SCALE for r in g['pairs']}
    U=np.stack([vec[k] for k in ids])
    at=np.array(f['at'])
    # The matrix contains actual central half-differences along tested vectors.
    A=np.array([f['measured'][k]['odd'] for k in ids]).T
    forward=.7*A[0]+.3*A[2];left=.7*A[1]+.3*A[3]
    u={'A':forward,'B':left,'C':-A[4]}[branch]
    if norm(u)<1.e-7:return []
    def value(c,correct):
        z=at+A@c
        y=u@c
        cost=0.
        if correct:
            if branch=='A':
                cost=.85*max(0.,max(abs(z[1]),abs(z[3]))-.12)
            elif branch=='B':
                cost=.18*max(.04,norm(left))/max(norm(forward),.02)*((.7*z[0]+.3*z[2])-(.7*at[0]+.3*at[2]))
                cost+=.04*max(0.,abs(z[6])-4.)+.12*abs(z[1]-z[3])
            else:
                target=.90*min(response('LC')[[0,2]])
                cost=2.*max(0.,target-min(z[[0,2]]))
                # Prefer a smaller loss of translation when jitter reductions are comparable.
                cost+=.15*norm(u)*max(0.,-forward@c)/max(.01,norm(forward))
        # Smoothly favour a gradient mixture over snapping to a single measured vertex.
        return -y+cost+.34*norm(u)*(c@c)
    proposals=[]
    for correction in (False,True):
        initial=unit(u);initial/=abs(initial).sum()
        constraints=[dict(type='ineq',fun=lambda c:1.-abs(c).sum()),
                     dict(type='ineq',fun=lambda c:u@c-.23*max(abs(u)))]
        if correction and branch=='C':
            constraints.append(dict(type='ineq',fun=lambda c:min((at+A@c)[[0,2]])-.90*min(response('LC')[[0,2]])))
        opt=minimize(lambda c:value(c,correction),initial,method='SLSQP',constraints=constraints,
                     options={'maxiter':130,'ftol':1.e-10},bounds=[(-1.,1.)]*len(ids))
        c=opt.x if opt.success and np.isfinite(opt.x).all() else initial
        c=c/max(1.,abs(c).sum())
        offset=c@U
        if norm(offset)<1e-6:continue
        x=coords(parent)
        for frac in (1.,.7,.45,.25):
            point=np.round(x+frac*offset*SCALE,11)
            try:
                geo=trial(point,x)
                if geo['step']['rms_um']>min(65,48*g['radius']):continue
                y={KEYS[k]:predict(f,k,frac*offset) for k in keep}
            except (ValueError,AssertionError):continue
            identical=next((r['input']['name'] for r in proposals if norm(point-np.array(r['input']['shape']))<1.e-7),None)
            name=identical or lookup(point) or tag+('C' if correction else 'P')
            proposals.append(dict(input=plan(name,point,'corrected' if correction else 'primary'),
                prediction=y,geometry=geo,coordinates=c*frac,axes=ids,converged=bool(opt.success)))
            break
    return proposals
def choose(parent,b,g,props):
    pool=[(r['input']['name'],r['input']['role']) for r in props]+[(k['name'],'probe') for k in items(g)]
    results=[]
    for n,kind in pool:
        ok=admissible(n,parent,b)
        row=dict(case=n,role=kind,usable=ok)
        if solved(n):row.update(benefit=benefit(n,b),gain=benefit(n,b)-benefit(parent,b))
        results.append(row)
    # Prefer an accepted corrected proposal; never claim a fallback as a correction.
    def acceptable(x):return x['usable'] and x['gain']>0
    best=next((x for x in results if x['role']=='corrected' and acceptable(x)),None)
    if not best:
        feasible=[x for x in results if acceptable(x)]
        best=max(feasible,key=lambda x:x['gain']) if feasible else None
    selected=parent if not best else best['case']
    rho=None
    if best and best['role']!='probe':
        z=next(r for r in props if r['input']['role']==best['role'])
        k={'A':0,'B':1,'C':4}[b]
        pred=z['prediction'][KEYS[k]]-response(parent)[k]
        if abs(pred)>.002:rho=float((response(selected)[k]-response(parent)[k])/pred)
    factor=.58 if best is None or (rho is not None and rho<.25) else (1.2 if rho is not None and rho>=.75 else .92)
    identical=len(props)==2 and props[0]['input']['name']==props[1]['input']['name']
    return dict(parent=parent,selected=selected,accepted=bool(best),role=best['role'] if best else 'hold',
            same_as_primary=bool(identical),
            candidates=results,ratio=rho,next_radius=max(.28,min(1.30,g['radius']*factor)))
def directions(b,f,last):
    # Re-measure two local directions, including an independent correction.
    idx={'A':0,'B':1,'C':4}[b]
    def fitted(i,fallback):
        m=f['models'][i]
        return unit(np.array(m['g_projected'])) if m and norm(m['g_projected'])>1.e-7 else fallback
    a=fitted(idx,np.eye(D)[{'A':0,'B':3,'C':2}[b]])
    b0=fitted(0 if b!='A' else 1,np.eye(D)[0 if b!='A' else 3])
    if last['accepted']:
        step=(coords(last['selected'])-coords(last['parent']))/SCALE
        a=unit(.65*a+.35*unit(step)*(1 if a@step>=0 else -1))
    if b=='A' and abs(response(last['selected'])[1])<.12:
        # A already travels straight: alternate symmetric directions for further progress.
        b0=np.eye(D)[np.argmin(abs(a[:3]))]
    v=b0-a*(a@b0)
    if norm(v)<.14:v=np.eye(D)[np.argmin(abs(a))];v-=a*(a@v)
    return [a.tolist(),unit(v).tolist()]
