"""Small-budget paired block search. No native solves and no score selection here."""
import itertools,math
import numpy as np
from native import HOME,read,prepare,job,whitelist,baseline,hashobj
from geometry import design,alt,zero,inspect,reference

CFG=read(HOME/'config.json')
KS=(1,2,3)
G=np.array([[1]+[1-2*int(v) for v in f'{i:04b}'] for i in CFG['columns']]).T*(-1)**np.arange(13)
S0=CFG['S0']
def direction(k,label):
    j=int(label[1])-1
    return G[j,:4+3*k] if label[0]=='G' else np.array(CFG['A'][k-1][j])
def directions(labels):
    out={}
    for k in KS:
        for mode in 'GA':
            rows=[direction(k,s).tolist() for s in labels if s[0]==mode]
            out[mode+str(k)]=dict(rows=rows,rank=int(np.linalg.matrix_rank(rows)) if rows else 0)
    return out
def radius(label):
    j=int(label[1])
    return .30/j**.101 if label[0]=='G' else [5,4,3][j-1]
def shift(center,label,c):
    b=np.array(center['b']); n=np.array(center['n'])
    delta=direction(len(n),label)
    if label[0]=='G': b=b+c*delta
    else: n=(n+c*delta)%24
    return dict(b=b.tolist(),n=n.tolist())
def feasible(center):
    spec=job(design(center))
    prepare(spec)
    return spec
def pair(centers,label):
    reasons=[]
    for h in range(7 if label.startswith('G') else 1):
        c=radius(label)/(2**h) if label.startswith('G') else radius(label)
        side={}
        try:
            for k in KS:
                a,b=[feasible(shift(centers[k-1],label,c*i)) for i in (1,-1)]
                if label.startswith('A'): whitelist(a,b)
                if prepare(a)[0]==prepare(b)[0]: raise RuntimeError('identical probes')
                side[f'K{k}p']=a;side[f'K{k}m']=b
            return c,side,reasons
        except ValueError as e:
            reasons.append(dict(c=c,k=k,reason=str(e)))
    return None,{},reasons
def update(centers,label,c,scores,epsilon,nextg):
    if c is None or any(scores.get(f'K{k}{s}') is None for k in KS for s in 'pm'):
        return centers,[dict(reason='global_skip',D=None)]*3
    j=int(label[1]); new=[]; details=[]
    for k,center in enumerate(centers,1):
        D=scores[f'K{k}p']-scores[f'K{k}m']
        delta=direction(k,label)
        info=dict(D=D,delta=delta.tolist(),weak=abs(D)<=epsilon,reason='')
        if label[0]=='A':
            m=0 if info['weak'] else min(c,max(1,math.ceil(c*abs(D)/S0)))
            offset=int(np.sign(D))*m
            proposed=shift(center,label,offset)
            info.update(ticks=offset,reason='within_repeat_line' if not m else '')
        else:
            eta=.08/(1+(j-1)/4)**.602
            gradient=D*delta/(2*c*S0)
            step=eta*gradient
            for block,limit in zip(np.split(step,[5,5+k,5+2*k]),[.16,.24,.20,.25]):
                if len(block): block/=max(1.,np.max(abs(block))/limit)
            proposed=center
            info.update(eta=eta,gradient=gradient.tolist(),step=step.tolist(),alpha=0,backtrack=[])
            for h in range(7):
                alpha=2.**-h
                test=dict(center,b=(np.asarray(center['b'])+alpha*step).tolist())
                try:
                    feasible(test)
                    if nextg:
                        for sign in (1,-1): feasible(shift(test,nextg,sign*radius(nextg)/8))
                except ValueError as e:
                    info['backtrack'].append([alpha,str(e)])
                    continue
                proposed=test;info['alpha']=alpha
                break
            if not info['alpha']: info['reason']='no_feasible_step'
            elif D==0: info['reason']='equal'
        assert (center['b']==proposed['b'] if label[0]=='A' else center['n']==proposed['n'])
        new.append(proposed);details.append(info)
    return new,details
def enough(valid,remaining):
    return all(sum(l.startswith(t) for l in valid+remaining)>=n for t,n in [('G',4),('A',2)])
def project(centers):
    z=np.mean([c['b'][:5] for c in centers],axis=0)
    reasons=[]
    for gamma,beta in itertools.product([1,.5,.25,.125,.0625,0],repeat=2):
        review={}; plans=[]
        try:
            for k,c in enumerate(centers,1):
                latent=dict(b=[*(z*beta),*(np.array(c['b'][5:])*gamma)],n=c['n'])
                before=design(latent)
                o=design(latent,True)
                p=dict(o,n=[0]*k)
                ref=design(dict(latent,n=[0]*k),True,True)
                group={'I':design(c),'R':ref,'P':p,'O':o}
                if k>1:group['A']=dict(o,n=alt(k))
                for name,d in group.items():
                    spec=job(d)
                    prepare(spec)
                    if name!='I':
                        prepare(job(d,accuracy='fine'))
                    if name in ('O','A'):
                        for acc in ['nominal','fine','half']:
                            whitelist(job(p,accuracy=acc),job(d,accuracy=acc))
                    review[f'{name}-K{k}']=spec
                plans.append(dict(k=k,before=before,after=o,reference=ref,stats=reference(o),
                    before_stats=reference(before),clearance=inspect(o),reference_clearance=inspect(ref),
                    deviation={key:(np.array(o[key])-before[key]).tolist() for key in ['x','y','V','L','z']}))
        except ValueError as e:
            reasons.append(dict(k=k,gamma=gamma,beta=beta,reason=str(e)))
            continue
        extra={}
        for name,s in review.items():
            if name.startswith('I'):continue
            for acc in ('half','fine'):extra[name+'-'+acc]=job(s['design'],accuracy=acc)
            if name.startswith('O'):
                for mu in ('low','high'):extra[name+'-'+mu]=job(s['design'],mu)
        return dict(z_bar=z.tolist(),beta=beta,gamma=gamma,N=round(o['a']*160),plans=plans,
                    rejected=reasons,inputs={k:prepare(v)[1]['input_sha'] for k,v in {**review,**extra}.items()}),review,extra
    raise ValueError('no common tooling')
def checks():
    return {'CTRL-P1':job(baseline(1),'strip'),'CTRL-P2':job(baseline(1),'dark'),
            'CTRL-P3':job(baseline(2,True),'free')}
def controls():
    inputs={f'B{k}-{m}':job(baseline(k,m=='A')) for k in KS for m in ('P' if k==1 else 'PA')}
    for k in (2,3):whitelist(inputs[f'B{k}-P'],inputs[f'B{k}-A'])
    inputs['CTRL-P4']=job(baseline(3,True))
    return inputs
