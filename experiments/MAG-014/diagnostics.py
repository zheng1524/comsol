"""Offline checks: feature mechanism, independent adjoint check, and optional finer controls."""
from actions import *
import csv,io
def table(name,rows):
    if not rows:return
    keys=list(dict.fromkeys(k for r in rows for k in r))
    s=io.StringIO();w=csv.DictWriter(s,fieldnames=keys,lineterminator='\n')
    w.writeheader()
    for r in rows:
        w.writerow({k:json.dumps(v,ensure_ascii=False,default=native) if isinstance(v,(list,dict,np.ndarray,tuple)) else v for k,v in r.items()})
    write(OUT/(name+'.csv'),s.getvalue())
def source_checks():
    model=load(C/'model.npz')
    summary=read(C/'source.json');r=read(C/'score.json')
    assert r['sealed']==filehash(C/'sealed.json') and filehash(C/'model.npz')==summary['model']
    table('screen',[{k:v for k,v in row.items() if k!='profile'} for row in r['rows']])
    table('features',summary['ablation'])
    o=observations(SRC);s=Space(o);sg=o['signals'];Xn=sg['reference_nodes_mm'][:,0]
    y=history(o);z=y.mean(0)
    by_x=np.unique(Xn)
    traj=np.stack([z[:,Xn==x].sum(1) for x in by_x])
    weight=traj.sum(1)/traj.sum()
    u,w,F=predictor(o,s,model)
    assert sha(u)==summary['direction']
    v=s.move(u);h=.0001
    fd=np.vdot(w,occupied(s.b,s.f[0]+h*v)-occupied(s.b,s.f[0]-h*v))/(2*h)
    np.testing.assert_allclose(fd,s.pull(w)@u,rtol=1e-5)
    # Example selected only on source: the most positive predicted added volume per X slice.
    proxy=s.L(u).sum((1,2));ix=proxy.argmax()
    near=np.argmin(abs(by_x-X[ix]))
    ids=Xn==by_x[near]
    coeff=model['a']/model['scale']
    excerpt=dict(reference_x=by_x[near],time_signal=traj[near],mode_response=F[:,ids].sum(1),weighted_response=coeff*F[:,ids].sum(1),
                 L_peak_mm=X[ix],smooth_delta=proxy[ix])
    put(C/'chain.json',dict(early_late_raw_cos=cosine(y[:2].mean(0),y[2:].mean(0)),fd=fd,adjoint=s.pull(w)@u,example=excerpt))
    pack(C/'series.npz',x=by_x,load=traj,weight=weight,feature=np.stack([F[:,Xn==x].sum(1) for x in by_x]),mix=coeff@model['U'])
    table('stations',[dict(x=x,share=a,peak_frame=row.argmax(),above_half_peak=(row>row.max()/2).sum()) for x,a,row in zip(by_x,weight,traj)])
    checks=[]
    for name in ('D_M2','D_M3'):
        p=read(PLAN/(name+'.json'));g=grads(A,['D'])['D']
        t=fields(name)[1];raw=fields(A)[1];diff=np.subtract(t,raw)
        checks.append(dict(tag=name,linear=p['linear'][0],after_repair=np.vdot(g,diff),residual=np.vdot(g,diff)-p['linear'][0],cores_equal=hashes(raw)[1:]==hashes(t)[1:]))
    if not (PLAN/'D_repaired.json').exists():record(PLAN/'D_repaired.json',dict(checks=checks))
    print('scalar',fd,s.pull(w)@u,excerpt['reference_x'],excerpt['weighted_response']);print('repaired',checks)
def dense():
    path0=OUT/'resolution.json'
    if path0.exists():return
    assert read(OUT/'tests/D_decision.json')['proceed']
    import shape
    original=shape.matrices;mdl=load(C/'model.npz');g=grads(A,['D'])['D']
    o=inputs(A)
    def one():
        b=Space(o);m,w,_=predictor(o,b,mdl);u=b.field(g)
        norm=np.linalg.norm(u);z=u-m*(m@u)
        return dict(count=len(m),cos=cosine(m,u),E=cosine(m,u)**2,residual_norm=np.linalg.norm(z),norm=norm),b.L(m),b.L(unitvec(u)),b.L(unitvec(z))
    coarse=one()
    def finer(k):
        if k.startswith('core'):return original(k)
        return tuple(cardinal(i,3) for i in ((0,2) if k=='local' else (0,1)))
    try:
        shape.matrices=finer;fine=one()
    finally:shape.matrices=original
    put(path0,dict(base=coarse[0],fine=fine[0],field_cos=[cosine(a,b) for a,b in zip(coarse[1:],fine[1:])],frozen_model=filehash(C/'model.npz'),
        order=['M2','M3','perp'],new_cost=[0,0],gradient='reprojected current 019 A raw derivative'))
if __name__=='__main__':source_checks()

def transfer_checks():
    # Descriptive only. The two regional cuts are introduced after grading.
    assert read(C/'sealed.json') and read(C/'score.json')
    mdl=load(C/'model.npz');rows=[];samples=[]
    for t in [SRC,A,TGT]:
        o=observations(t);z=history(o).mean(0);U=mdl['U'];F=U@z
        xx=o['signals']['reference_nodes_mm'][:,0];x=np.unique(xx)
        y=np.stack([z[:,xx==p].sum(1) for p in x]);w=(mdl['a']/mdl['scale'])@U@y.T
        rows.append(dict(id=t,energy=np.linalg.norm(F)**2/np.linalg.norm(z)**2,load_peak=x[y.sum(1).argmax()],
            max_weight_x=x[w.argmax()],min_weight_x=x[w.argmin()],weight_high_x=w[x>=75].sum(),
            weight_near82=w[np.argmin(abs(x-82))]))
        for i,a in enumerate(x):
            samples.append(dict(id=t,x=a,total_load_fraction=y[i].sum()/y.sum(),max_frame=int(y[i].argmax()),weight=w[i]))
    table('localization',rows);table('reactions',samples)
    return rows
