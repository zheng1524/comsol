"""Pre-register directions, common derivative checks, validate every physical trial."""
from actions import *
TEST=OUT/'tests'
def report_trial(tag):
    dest=TEST/(tag+'.json')
    if dest.exists():return read(dest)
    p=read(PLAN/(tag+'.json'));r=observe(tag)
    valid='outputs' in r
    act=np.array(r['outputs'])-p['baseline'] if valid else None
    accepted=bool(valid and r['ok'] and act[0]>.003)
    rec=dict(id=tag,parent=p['parent'],prediction=p['prediction'],actual=act,accepted=accepted,hard=r['ok'],
             issues=r['issues'] or ([] if accepted else ['gain']),guard_crossed=r.get('guard_crossed',[]),rms=p['rms'],peak=p['peak'],registered=p['at'])
    record(dest,rec);log('trial',tag,act,rec['issues']);return read(dest)
def fd(parent,raw,prefix):
    dest=PLAN/(prefix+'_fd.json')
    if dest.exists():return read(dest)
    p=PLAN/(prefix+'_pair.json');h=.001
    z,f=fields(parent);t=fields(raw['tag'])[1]
    m=model(parent);tags=[]
    # At a sample exactly on the demoulding boundary the negative probe can
    # open a slit. Use the same sign-safe tangent for both probes and the VJP.
    v=np.subtract(t,f);cross=abs(np.asarray(f))<=h*abs(v)
    count=(cross & (v!=0)).sum((1,2,3));total=np.linalg.norm(v)
    v[cross]=0
    projected=np.array([dot(g,v) for g in grads(parent).values()])
    repair=dict(held=count,relative_removed=np.linalg.norm(v-np.subtract(t,f))/total,original=raw['prediction'])
    for sign,key in [(1,'p'),(-1,'m')]:
        trial=[x+y*(sign*h) for x,y in zip(f,v)]
        ng=Grid(z,.52,trial);geo=inspect(trial,z['Q'])
        assert geo['ok'] and np.array_equal(ng.index,m.index)
        tag=prefix+'_fd'+key
        save(tag,parent,trial,geo,probe=raw['tag'],scale=sign*h)
        tags.append(tag)
    if not p.exists():record(p,dict(parent=parent,tags=tags,h=h,same_active=True,hashes=[read(path(t))['hashes'] for t in tags],projected=projected,repair=repair))
    plus,minus=pool2(observe,tags)
    a=np.array(plus['outputs']);b=np.array(minus['outputs']);mid=np.array(result(parent)['outputs'])
    d=(a-b)/(2*h);pred=projected;noise=np.array(frozen()['FD_delta_floor'])
    err=abs(pred-d)/np.maximum(abs(d),noise/h)
    valid=(err<=.05)&(np.minimum(abs(pred),abs(d))*h>noise)
    q0,q1=[trajectory(t)['ratio'][160:320] for t in tags]
    row=dict(predicted=pred,actual=d,relative=err,plus=(a-mid)/h,minus=(mid-b)/h,weak_flips=((q0<.1)!=(q1<.1)).sum(),
             verified=[n for n,v in zip(NAMES,valid) if v])
    record(dest,row);log('directions verified',row['verified'],err)
    return row

def bstep(parent,num):
    prefix='B'+str(num);state=TEST/(prefix+'_decision.json')
    if state.exists():return read(state)
    if num==2:reverse(parent,['D','lateral','weak','tilt'])
    s=Space(inputs(parent),False);gs=list(grads(parent).values())
    G=np.stack([s.field(g) for g in gs]);n=np.linalg.norm(G,axis=1)
    reduced=G/np.maximum(n,1e-22)[:,None]
    def arm(key,valid=(),target=.011):
        return fit(s,G[0],prefix+'_'+key,parent,False,min(target,.011),valid,gs,G)
    # Only a geometry definition is used for the FD direction.
    fdir=register(arm('tangent'))
    test=fd(parent,fdir,prefix)
    valid=test['verified']
    summary=dict(parent=parent,norm=n,cosines=reduced@reduced.T,fd=test,selected=None,half=False)
    if 'D' not in valid:
        record(state,dict(summary,stop='unverified_D'));return read(state)
    fixed=arm('projected',valid,fdir['rms'])
    target=min(fdir['rms'],fixed[0]['rms'])
    if num==1:
        raw=arm('raw',(),target)
        if not matched([raw,fixed]):
            fixed=arm('projected',valid,raw[0]['rms'])
        assert matched([raw,fixed])
        original=register(raw)
        summary['reference']=original['tag']
    adj=register(fixed);summary['first']=adj['tag']
    if num==1:
        if original['hashes']==adj['hashes']:
            summary['same']=True;done=report_trial(adj['tag']);summary['reference']=adj['tag']
        else:_,done=pool2(report_trial,[original['tag'],adj['tag']])
    else:done=report_trial(adj['tag'])
    used=any(r['label'].endswith('_half') for r in ledger()['items'])
    if not done['accepted'] and not used:
        retry=register(arm('half',valid,adj['rms']/2))
        done=report_trial(retry['tag']);summary['half']=True
    if done['accepted']:summary['selected']=done['id']
    else:summary['stop']='no_accepted_projected_step'
    record(state,summary)
    return read(state)
def dfirst():
    if not read(C/'score.json')['D']:return None
    if not (PLAN/'D_M2.json').exists():dplan()
    dest=TEST/'D_decision.json'
    if dest.exists():return read(dest)
    full,small=pool2(report_trial,['D_M3','D_M2'])
    valid=full['accepted'];improved=small['accepted']
    ratio=small['actual'][0]/full['actual'][0] if valid and small['actual'] is not None else None
    if improved and valid:
        a,b=[np.array(result(t)['outputs'][1:]) for t in ['D_M3','D_M2']]
        stable=bool(np.all(b<=a) and np.any(b<.8*a))
        proceed=bool(ratio>=.70 or (ratio>=.40 and stable))
    else:stable=bool(improved and not full['hard']);proceed=stable
    record(dest,dict(ratio=ratio,stable=stable,proceed=proceed,D1=full['accepted'],D2=improved))
    return read(dest)
if __name__=='__main__':
    with exclusive():
        if sys.argv[1]=='D':dfirst()
        elif sys.argv[1]=='B':bstep(A,1)
        else:raise ValueError('bad phase')
