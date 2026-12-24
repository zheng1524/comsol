"""One predeclared trial per method. Both use the same geometry degrees of freedom.
No dynamic line search. Small feasibility corrections precede scoring.
"""
from front import *
from changes import *
from shape import *

def make_basis(f,c,selected):
    b=Basis(f,np.asarray(c),np.asarray(selected,dtype=bool))
    # Freeze the actual clipping planes, leave hardware, ports and magnetic axes fixed.
    wall=np.minimum(np.minimum(X,100-X)[:,None,None],np.minimum(Y,18-Y)[None,:,None])
    b.guard=np.minimum(wall,12-abs(Z)).clip(0,1)
    # An old union field can be almost zero near a *different* component.
    # Confine each continuous correction and its volume shift to its own interface.
    b.near=[np.clip(2.5-H*nd.distance_transform_edt(a<=0),0,1) for a in f[1:]]
    for k,(i,w) in b.weights.items():
        if i==0:b.weights[k]=(i,w*b.guard)
        else:b.weights[k]=(i,w*b.near[i-1])
    return b

def apply(b,q,repair=None):
    arr=b.move(q);t=[x+a for x,a in zip(b.fields,arr)]
    # A volume correction has zero displacement on the fixed domain boundary.
    def one_interval(a):
        # 011 single-filament Z envelope, restricted to newly interrupted positive rays.
        filled=demould(a)
        return np.where((a<=0)&(filled>0),filled,a)
    if repair is None:
        def shell(s):
            a=one_interval(t[0]+s*b.guard)
            return volume(a)-window(a,b.c,n=36)[0]-VQ.sum()-13200
        s=brentq(shell,-.5,.5,xtol=1e-9)
        u=brentq(lambda z:sum(volume(one_interval(a+z*w)) for a,w in zip(t[1:],b.near))-2800,-.5,.5,xtol=1e-9)
        repair=[s,u]
    return [one_interval(t[0]+repair[0]*b.guard),*[one_interval(a+repair[1]*w) for a,w in zip(t[1:],b.near)]],repair

def reconstruct(d):
    f=decode(d)[0]
    if 'local_step' not in d:return f
    step=d['local_step']
    if 'fd' in step:
        target=reconstruct(read(OUT/'plans'/(step['plan']+'.json'))['design'])
        return [a+(z-a)*step['fd'] for a,z in zip(f,target)]
    b=make_basis(f,d['Q'][1],step['selected'])
    return apply(b,step['q'],step['repair'])[0]

def physical(b,control,amount):
    # Same two target RMS displacements for both proposals, independent of score.
    q={k:v.copy() for k,v in control.items()}
    for it in range(2):
        a=b.move(q)
        ratios=[]
        for i,(f,t) in enumerate(zip(b.fields,a)):
            p=edge(f);z=interp(t,p)
            gn=np.linalg.norm(np.column_stack([interp(v,p) for v in deriv(f)]),axis=1)
            ratios.append(np.sqrt(np.mean((z/gn.clip(.25))**2)))
        factors=[amount/max(ratios[0],1e-12),amount/max(np.mean(ratios[1:]),1e-12)]
        for k in q:q[k]*=factors[int(k.startswith('core'))]
        safety=max(abs(b.lift(k,v)).max()/(.17 if k=='local' else .33) for k,v in q.items())
        if safety>1:
            for k in q:q[k]/=safety
            break
    return q

def propose(tag):
    doc=OUT/'plans'/(tag+'.json')
    if doc.exists():
        rec=read(doc);assert rec['hash']==fingerprint('shape comparison changes') and rec['physics']==physics
        return rec
    ground=worst(tag);d=get(tag)['z'];f=decode(d)[0]
    grad=reverse(tag,ground)
    diff=abs(result3(tag,'H')['D']-result3(tag,'L')['D'])
    if diff<S['tie_mm']:
        g2=reverse(tag,'H' if ground=='L' else 'L')
        grad=[(x+y)/2 for x,y in zip(grad,g2)]
    a=trajectory(label(tag,ground))
    patch=patch_mask(dict(first=160,mass=a['mass'],patch=a['patch'][160:]),np.array(d['Q'][1]))
    b=make_basis(f,d['Q'][1],patch['chosen'])
    _,tan,jac,vol,weights=slope(b,grad)
    # A signed joint perturbation on that same basis. The 2D candidates also moved
    # devices and directions, so they are not paired with a shape-only gradient.
    rng=np.random.default_rng([12,get(tag)['seed'],get(tag)['n']])
    random={k:rng.choice([-1.,1.],size=v.shape) for k,v in tan.items()}
    for core in (False,True):
        keys=[k for k in tan if k.startswith('core')==core]
        lam=sum((vol[k]*random[k]).sum() for k in keys)/max(1e-16,sum((vol[k]**2).sum() for k in keys))
        for k in keys:random[k]-=lam*vol[k]
    summary=dict(base=tag,ground=ground,gap=diff,patch=patch,attempts=[],planned=[],physics=physics,hash=fingerprint('shape comparison changes'))
    for amount in [.022,.011,.0055]:
        trials=[];target=amount
        for name,vec in [('gradient',tan),('joint',random)]:
            q=physical(b,vec,target)
            trial,repair=apply(b,q)
            geo=inspect(trial,d['Q'])
            ids=correspondence(f,trial)
            resp=dict(name=name,mm=target,geometry=geo['reason'],repair=repair,matched=ids['matched'])
            summary['attempts'].append(resp)
            if not geo['ok'] or not ids['matched']:break
            motion=movement(f,trial)
            rms=np.sqrt(np.mean([h['rms']**2 for h in motion]))
            peaks=[u['peak'] for u in motion]
            loc=abs(b.lift('local',q['local'])).max() if 'local' in q else 0.
            resp.update(peaks=peaks,rms=rms,local_peak=loc)
            if peaks[0]>.65 or max(peaks[1:])>.55 or loc>.200001:break
            parts={k:float((v*jac[k]).sum()) for k,v in q.items()}
            pred=[dot(u,y-x) for u,x,y in zip(grad,f,trial)]
            parts['volume_and_demould']=sum(pred)-sum(parts.values())
            plan_id=tag+'_'+name
            obj=deepcopy(d)
            obj['local_step']=dict(q=q,selected=patch['chosen'],repair=repair)
            trials.append(dict(id=plan_id,base=tag,design=obj,geometry=geo,mapping=ids,components=parts,
                actual_surface=motion,prediction=sum(pred),by_material=pred,rms=rms,ground=ground,kind=name))
            target=rms
        if len(trials)!=2:continue
        if not .6<trials[1]['rms']/max(1.e-12,trials[0]['rms'])<1.6:continue
        for trial in trials:
            put(OUT/'plans'/(trial['id']+'.json'),trial)
            summary['planned'].append(trial['id'])
        break
    put(doc,summary);log(tag,'matched plans',summary['planned'],summary['attempts'])
    return read(doc)

def derivative(plan):
    base=plan['base'];g=plan['ground']
    dest=OUT/'plans'/(base+'_fd.json')
    if dest.exists():return read(dest)
    obj=get(base)['z'];f=decode(obj)[0]
    other=reconstruct(plan['design'])
    ref=Grid(obj,S['mu'][g],f)
    pair=[]
    for h in [1.e-3,1.e-4,1.e-5]:
        pair=[]
        for sign in (1,-1):
            d=deepcopy(obj);d['local_step']=dict(fd=h*sign,plan=plan['id'])
            fields=[x+(v-x)*h*sign for x,v in zip(f,other)]
            if not inspect(fields,obj['Q'])['ok']:break
            if not np.array_equal(Grid(d,S['mu'][g],fields).index,ref.index):break
            pair.append((d,fields))
        if len(pair)==2:break
    rec=dict(ok=False,base=base,ground=g)
    if len(pair)!=2:
        rec.update(reason='no_feasible_fixed_active_set')
    else:
        def sample(i):
            d,fields=pair[i]
            return run3(base+['_fdP','_fdM'][i],g,fields=fields,d=d)
        with ThreadPoolExecutor(2) as p:a,b=p.map(sample,range(2))
        rec.update(h=h,plus=a['D'],minus=b['D'],predicted=plan['prediction']*h)
        if a['numeric'] and b['numeric']:
            y=(a['D']-b['D'])/2;x=rec['predicted']
            rel=abs(x-y)/max(abs(x),abs(y),1e-14)
            rec.update(actual=y,relative=rel,ok=bool(x*y>0 and rel<.2 and abs(y)>1e-8))
            t0=trajectory(label(base,g))
            def switch(u):
                a=trajectory(u['name'])
                return int(np.count_nonzero((t0['pressure']>1e-6)!=(a['pressure']>1e-6)))
            rec.update(changed_contact_nodes=[switch(a),switch(b)])
        else:rec.update(reason='invalid_FD')
    put(dest,rec);log('directional check',rec)
    return rec
def compare(tag):
    summary=propose(tag)
    dest=OUT/'plans'/(tag+'_accept.json')
    if dest.exists():return read(dest)
    rows=[]
    if summary['planned']:
        p=read(OUT/'plans'/(summary['planned'][0]+'.json'))
        fd=derivative(p)
        for name in summary['planned']:
            q=read(OUT/'plans'/(name+'.json'))
            decision=dict(tag=name,kind=q['kind'],predicted=q['prediction'],per_block=q['components'],rms=q['rms'],
                          actual=None,accepted=False)
            if not fd['ok'] and q['kind']=='gradient':
                decision['reason']='derivative_unverified'
            else:
                runs=dual(name,fields=reconstruct(q['design']),d=q['design'])
                good=all(x['numeric'] for x in runs)
                decision['D']=[x['D'] for x in runs]
                if good:
                    dj=min(decision['D'])-result3(tag,summary['ground'])['D']
                    accepted=bool(all(x['usable'] for x in runs) and dj>S['noise_floor_mm'])
                    decision.update(actual=dj,accepted=accepted,reason='accepted' if accepted else
                        ('motion' if not all(x['usable'] for x in runs) else 'no_gain'))
                else:decision.update(reason='invalid',issues=[x['issues'] for x in runs])
            rows.append(decision)
    put(dest,rows);return rows

if __name__=='__main__':
    with exclusive():
        for tag in read(OUT/'qualified.json')['accepted']:propose(tag)
