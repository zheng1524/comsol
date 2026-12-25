"""Source only. Uncentred reaction modes and a single regularized linear readout."""
from labels import *
def discover():
    o=observations(SRC);b=Space(o);g=signed(SRC,o)
    # Before fitting, commit to a reproducibility test and an ablation.
    spec=dict(train=SRC,replication='freeze temporal shapes from early two cycles; compare resulting body action with later two cycles, same signed coefficients',
        min_repeat_cos=.90,min_train_E=.50,energy=.99,ridge=.01,simplify_delta_E=.02,
        prior='unfiltered node normal forces on all active nodes. Full period. No fixed hotspots or facing mask in extractor.',
        source_inspection='peak times vary, some stations bear load for twice as many frames. Node forces repeat across halves (cosine 0.99970). Source local block accounts for 0.33047 of 0.34326 body linear increment.',
        count='smallest rank reaching the specified energy on early two cycles',label_count=1)
    record(C/'criterion.json',spec)
    y=history(o);x=y[:2].mean(0)
    u,s,_=np.linalg.svd(x,full_matrices=False)
    e=np.cumsum(s**2)/np.sum(s**2)
    U=u[:,:np.searchsorted(e,spec['energy'])+1].T
    for row in U:
        if row[np.argmax(abs(row))]<0:row*=-1
    F=dictionary(o,b,U,slice(0,2));G=dictionary(o,b,U,slice(2,None))
    scale=np.linalg.norm(F,axis=0);Z=F/scale
    a=np.linalg.solve(Z.T@Z+spec['ridge']*np.eye(len(U)),Z.T@g)
    single=Z.T@unitvec(g);strong=np.argmax(abs(single))
    before=unitvec(Z@a)@unitvec(g)
    if before**2-single[strong]**2<spec['simplify_delta_E']:
        a[:]=0;a[strong]=np.sign(single[strong])
    early=unitvec(Z@a);late=unitvec((G/scale)@a)
    mdl=dict(U=U,a=a,scale=scale)
    main,w,Fnode=predictor(o,b,mdl)
    c=unitvec(g)@main
    rep=early@late
    ablation=[]
    for i in range(len(U)):
        z=a.copy();z[i]=0
        ablation.append(dict(mode=i+1,peak_frame=np.argmax(abs(U[i])),energy=s[i]**2/(s@s),norm=scale[i],coefficient=a[i],single_c=single[i],
           repeat=Z[:,i]@unitvec(G[:,i]),without_E=float((unitvec(Z@z)@unitvec(g))**2) if np.linalg.norm(z)>0 else 0.))
    passed=bool(rep>=spec['min_repeat_cos'] and c>0 and c*c>=spec['min_train_E'])
    pack(C/'model.npz',**mdl);pack(C/(SRC+'.npz'),direction=main,features=Fnode)
    pack(C/'source_label.npz',g=g)
    record(C/'source.json',dict(pass_gate=passed,energy=e[:len(U)],rank=len(U),early_fit=before,cosine=c,E=c*c,repeat=rep,
         strongest_E=max(single**2),ablation=ablation,normalization='source early L2 per pullback column',signature=b.signature(),direction=sha(main),
         code={f:filehash(ROOT/f) for f in ('observations.py','coordinates.py','discover.py')},model=filehash(C/'model.npz'),route='C-Auto',fallback=False))
    print('source',passed,len(U),c,c*c,rep,max(single**2),a)
if __name__=='__main__':discover()
