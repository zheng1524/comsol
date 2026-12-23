"""Record a joint physical gradient, project it, predict each block and only then run dynamics."""
from shape import *
from runs import *
from scipy.spatial.transform import Rotation
from scipy.optimize import least_squares
import csv

def dot(g,d):return float(np.einsum('ijk,ijk->',g,d))
def centroid(f):
    # Anti-aliased volume moments on the geometry lattice.
    q=np.clip(.5+f.ravel()/(H*1.3),0,1)
    return q@XYZ/q.sum()
def residual(f,new):
    a,b=centroid(f),centroid(new)
    ratio=(volume(new)/volume(f))**(1/3)
    p=edge(f)
    x=(p-a)*ratio
    g=norm(new)
    def fun(u):
        y=x@Rotation.from_rotvec(u[:3]).as_matrix().T+b+u[3:]
        iw=simplex(np.ascontiguousarray(y))
        return interp(new,iw=iw)/interp(g,iw=iw)
    opt=least_squares(fun,np.zeros(6),max_nfev=20)
    return dict(centroid_before=a,centroid_after=b,centroid_move=b-a,scale=ratio,
                rotation=opt.x[:3],translation_fit=opt.x[3:],rms_after_fit=np.sqrt(np.mean(opt.fun**2)))

def changes(old,new,c,motion):
    for i,(f,v,row) in enumerate(zip(old,new,motion)):
        common=np.minimum(f,v)
        x,y,z=[volume(a) for a in (f,v,common)]
        if i==0:
            x-=window(f,c)[0];y-=window(v,c)[0];z-=window(common,c)[0]
        else:row.update(residual(f,v))
        row.update(before=x,after=y,add_mm3=y-z,remove_mm3=x-z)
    return motion

def feasible(b,trial,step):
    cert=inspect(trial,b.c,True)
    if not cert['feasible']:return False,cert,[]
    movement_stats=movement(b.fields,trial)
    peaks=[r['peak'] for r in movement_stats]
    cert['peaks']=peaks
    if peaks[0]>S['limit_mm'][0] or max(peaks[1:])>S['limit_mm'][1]:
        cert.update(feasible=False,reason='surface_limit')
    if 'local' in step['q']:
        h=b.lift('local',step['q']['local'])[:,0,:]*b.mask
        cert['local_peak']=abs(h).max()
        if abs(h).max()>.200001:cert.update(feasible=False,reason='local_limit')
    return cert['feasible'],cert,movement_stats

def plan(base,tag,round_num,scale=1.,mode='joint',previous=None):
    dest=OUT/'plans'/(tag+'.json')
    if dest.exists():
        z=read(dest)
        assert z['base']==base and z['mode']==mode
        return z
    d=design(base);c=np.array(d['spec']['bay'])
    g=reverse(base,diagnostic=mode=='diagnostic' or (mode in ('body','cores') and not result(base)['valid']))
    f=fields_of(d)
    patch=patch_mask(base,c) if round_num>=2 else None
    use=patch['chosen'] if patch is not None and patch['chosen'].any() else None
    b=Basis(f,c,use)
    history=[]
    if mode in ('body','cores'):
        old=read(OUT/'plans'/(previous+'.json'))
        qa=old['step']['q']
        tan={k:np.array(v) if k.startswith('core')==(mode=='cores') else np.zeros_like(v) for k,v in qa.items()}
        raw=tan
        grad={k:b.pull(k,g[j]) for k,(j,w) in b.weights.items()}
        vc=weight=None
    else:
        raw,tan,grad,vc,weight=slope(b,g)
    rec=dict(tag=tag,base=base,round=round_num,mode=mode,started=now(),scale=scale,
             raw=raw,projected=tan,gradient=grad,volume_gradient=vc,area_weight=weight,
             history=history,patch=patch,feasible=False)
    for shrink in [1.,.65,.4,.25,.125,.0625,.03125,.015625]:
        q={k:a*shrink*scale for k,a in tan.items()}
        try:
            u,v=step_delta(b,q)
            ok,cert,mv=feasible(b,v,u)
        except ValueError as e:
            history.append([shrink,str(e)]);continue
        history.append([shrink,cert['reason'],cert.get('peaks',[])])
        if not ok:continue
        parts={k:float((a*grad[k]).sum()) for k,a in q.items()}
        touch=b.move(q)
        parts['demould']=dot(g[0],v[0]-u['repair'][0]-f[0]-touch[0])
        parts['volume_shell']=g[0].sum()*u['repair'][0]
        parts['volume_core']=sum(h.sum()*s for h,s in zip(g[1:],u['repair'][1:]))
        pred=[dot(a,x-y) for a,x,y in zip(g,v,f)]
        np.testing.assert_allclose(sum(pred),sum(parts.values()),rtol=1.e-8,atol=1.e-10)
        rec.update(feasible=True,step=u,actual_scale=scale*shrink,certificate=cert,
            displacement=changes(f,v,c,mv),prediction=sum(pred),by_phase=pred,by_control=parts,
            local_open=bool('local' in q and np.any(q['local'])),written=now())
        data=dict(d,tag=tag,steps=d['steps']+[u])
        put(OUT/'designs'/(tag+'.json'),data)
        break
    if not rec['feasible']:rec.update(reason='no feasible projected step',written=now())
    put(dest,rec)
    log('plan',tag,history,rec.get('prediction'))
    return rec

def evaluate(p):
    tag,base=p['tag'],p['base']
    dest=OUT/'decisions'/(tag+'.json')
    if dest.exists():return read(dest)
    r0=result(base)
    a=dict(tag=tag,base=base,round=p['round'],mode=p['mode'],J0=r0['J'],predicted=p.get('prediction'),
           J=None,accepted=False,reason='geometric_rejection')
    if p['feasible']:
        r=run(tag,design(tag))
        pred=p['prediction']
        noise=max(S['noise_floor_mm'],10*read(OUT/'pilot.json')['repeat'])
        gain=r['J']-r0['J'] if r['J'] is not None else None
        ok=r['valid'] and gain>noise
        reason='accepted' if ok else ('invalid_dynamics' if not r['valid'] else ('weak' if abs(gain)<=noise else 'no_gain'))
        diag=not r0['valid']
        a.update(J=r['J'],gain=gain,noise=noise,accepted=bool(ok and p['mode']=='joint'),
                 reason='invalid_baseline' if diag else (reason if p['mode']=='joint' else 'independent_'+reason),
                 ratio=gain/pred if gain is not None and pred>10*noise and r['valid'] and not diag else None,
                 valid=r['valid'],scale=p['actual_scale'],local=p['local_open'])
    a['finish']=now();put(dest,a)
    log('decision',tag,a['reason'],a['J'],a.get('gain'))
    return a

def audit_direction(p,suffix='',factor=1.0,local_only=False):
    dest=OUT/('direction'+suffix+'.json')
    if dest.exists():return read(dest)
    base=p['base'];tag=p['tag']
    d=design(base);f=fields_of(d);new=fields_of(design(tag))
    c=np.array(d['spec']['bay']);m=Grid(d,fields=f)
    if local_only:
        b=Basis(f,c,p['step']['patch'])
        v=b.move({'local':p['step']['q']['local']})
        pred=p['by_control']['local']
    else:
        v=[x-y for x,y in zip(new,f)]
        pred=p['prediction']
    # Cap predicted one-sided motion at about 0.5 microns for impact-sensitive paths.
    step=min(1.e-4,max(1.e-9,.0005/max(abs(pred),1.e-9)))*factor
    for j in range(7):
        pair=[[a+k*step*u for a,u in zip(f,v)] for k in (1,-1)]
        checks=[inspect(a,c,True) for a in pair]
        if all(r['feasible'] for r in checks) and all(np.array_equal(Grid(d,fields=a).index,m.index) for a in pair):break
        step*=.3
    else:raise ValueError('no symmetric short displacement')
    def probe(arg):
        label,fields=arg
        label+=suffix
        path=OUT/'probes'/(label+'.json')
        if path.exists():
            old=read(path)
            assert old['base']==base and old['direction']==tag and old['step']==step
            return old['score']
        model=Grid(d,fields=fields)
        with charge(label,'F',40000):
            z=run_forward(model)
        x=z['cm'][:,0]
        cost=(x[-1]-x[160])/4
        put(path,dict(base=base,direction=tag,step=step,score=cost,cm=z['cm'],stats=z['stats'],up=z['R'][:,4,1]))
        return cost
    pos,neg=parallel(probe,zip(['dir_pos','dir_neg'],pair),2)
    fd=(pos-neg)/(2*step)
    error=abs(fd-pred)/max(abs(fd),abs(pred),1.e-14)
    ok=error<.2 and fd*pred>0 and abs(pos-neg)>10*S['noise_floor_mm']
    data=dict(base=base,tag=tag,step=step,plus=pos,minus=neg,checks=checks,predicted=pred,local_only=local_only,
              fd=fd,relative=error,passed=bool(ok),time=now())
    put(dest,data);log('direction',pred,fd,error,ok)
    return data
