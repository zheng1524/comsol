"""No solving. Verify impact diagnostics, unchanged SI inputs and common numerical treatment."""
from contact14 import *
from jacobian14 import lattice,series
from diagnostics import table
from hourglass14 import stabilize
INPUTS=['Pair14.java','pair_geometry.py','config.json','material.py','mechanics.py','protocol.json']
SHORTS=['reference019','void019','hg019','hv019','hv019A','mx019','mx019A']
def limits(rows):
    return dict(min_J=min(r['min_J'] for r in rows),max_J=max(r['max_J'] for r in rows),
                min_dense_J=min(r['min_dense_J'] for r in rows),max_dense_J=max(r['max_dense_J'] for r in rows))
def clean(a):
    return [t[:240] for t in a if 'workplace' not in t and not t.startswith(('M14 NODE','M14 DATA','Memory:'))]
def projection_test(c):
    # Check the mixed-derivative stabilization against the node projection
    # programmed in the reference solver. Derivative of log-volume variance
    # includes the derivative of the mean, which cancels on summation.
    v=(c-c.mean(0));v/=abs(v).max(0)
    P=np.eye(8)-(1+v@v.T)/8
    mat=np.zeros((8,8))
    for i,j,k in [(0,1,2),(1,2,0),(0,2,1)]:
        mode=v[:,i]*v[:,j]
        derivative=(mode[None,:]+v[:,k,None]/np.sqrt(3)*(mode*v[:,k])[None,:])/8
        mat+=derivative.T@derivative
    Q=np.c_[np.ones(8),v]
    assert abs(mat-P).max()<1e-12 and abs(mat@Q).max()<1.e-12
    val=np.linspace(.75,1.23,8)
    def energy(a):return .5*np.var(np.log(a))
    grad=(np.log(val)-np.log(val).mean())/val/8
    h=1.e-6
    err=max(abs((energy(val+h*e)-energy(val-h*e))/(2*h)-g) for g,e in zip(grad,np.eye(8)))
    assert err<1.e-9
    return dict(max_matrix_error=abs(mat-P).max(),affine_error=abs(mat@Q).max(),variance_fd_error=err)
def model_check():
    lattices=[lattice(t) for t in (SRC,A)]
    x,e,N,B,pos,tb,w=lattices[0];wa=lattices[1][-1]
    tail=(w.mean(1)<.01)&(wa.mean(1)<.01)
    node_w=np.bincount(e.ravel(),(w@N).ravel())
    j=68;chosen=e[j][node_w[e[j]].argmin()]
    mask_info=dict(active=int(tail.sum()),disputed=np.flatnonzero((w.mean(1)<.01)!=(wa.mean(1)<.01)),
        effective_volume_fraction=[float(k[tail].sum()/k.sum()) for k in [w,wa]],min_octant=[w.min(),wa.min()],
        id=j,octant_weights=w[j],reference_points=pos[j],mean=w[j].mean(),node=chosen,node_xyz=x[chosen],
        incident_count=int((e==chosen).sum()),global_min_support_node=node_w.argmin(),support_weight=node_w[chosen],
        projection=projection_test(x[e[0]]))
    assert node_w.argmin()==chosen and w.min()>0 and wa.min()>0
    put(HERE/'model.json',mask_info)
    original=read(PAIR/'standard_3163_019.json')
    s=payload(SRC,.001,.96)
    assert hashlib.sha256(s.encode('ascii')).hexdigest()==original['source']
    rows=rawlogs(LOC/'standard_3163_019')
    err=next(i for i,t in enumerate(rows) if '非线性求解器不收敛' in t)
    put(HERE/'original_error.json',dict(name='standard_3163_019',source=original['source'],
        original_log=filehash(LOC/'standard_3163_019'/'batch.log'),messages=clean(rows[err-16:err+12])))
    return mask_info
def audit(name):
    rec=read(HERE/(name+'.json'))
    if rec['state']!='done':
        return dict(id=name,state=rec['state'],accepted=False)
    q=load(LOC/name/'q.npz');rows=series(name)
    vals=limits(rows)
    if not rec['full']:put(HERE/(name+'_jacobian.json'),rows)
    else:table('comsol/landing/'+name+'_jacobian',rows)
    tag=rec['tag']
    assert filehash(LOC/(tag+'_gauss.npz'))==rec['input_file']
    assert hashlib.sha256((LOC/name/'Pair14.java').read_text(encoding='ascii').encode('ascii')).hexdigest()==rec['source']
    np.testing.assert_allclose(q['cm'][0],read(PAIR/(tag+'_mesh.json'))['center'],atol=1.e-7)
    delta=None
    if tag==SRC:
        ref=load(LOC/'reference019/q.npz')
        delta=np.max(np.linalg.norm(q['cm'][:17]-ref['cm'][:17],axis=1))
    checks=dict(positive=vals['min_J']>0,bulk=vals['min_dense_J']>.5 and vals['max_dense_J']<1.6,
                dilation=max(rec['dilation'])<.1,at_rest=np.max(abs(q['nm'][0]))==0,contact=q['ratio'].max()>1)
    if not rec['full']:checks.update(through_impact=rec['end']>=.09,margin=vals['min_J']>.15 and vals['max_J']<4,
        prefix_match=bool(delta is None or delta<.01))
    else:checks.update(support=.8<q['ratio'][160:320].mean()<1.2,frames=len(q['cm'])==321)
    return dict(id=name,tag=tag,state='done',through_ms=rec['end']*1000,accepted=all(checks.values()),
                tests=checks,max_prefix_cm_error_mm=delta,peak_support=rec['peak_support'],**vals)
def gate():
    model_check()
    proof=[audit(n) for n in SHORTS]
    import re
    for name in ('hv019','hv019A'):
        w=LOC/name
        info=read(HERE/(name+'.json'))
        if w.exists():
            trace=[t for t in rawlogs(w) if re.match(r'^ *[0-9]+ +0[.]',t)]
            put(HERE/(name+'_stop.json'),dict(reason='Operator stopped short test after repeated step reductions near impact. Retain timing, exit code and last steps.',exit=info['batch']['exit_code'],steps=trace[-10:]))
    table('comsol/landing/shorts',proof)
    for name in SHORTS:
        p=HERE/(name+'.json');r=read(p)
        if r['state']=='done':
            q=load(LOC/name/'q.npz')
            pack(HERE/(name+'.npz'),**q)
    data=dict(at=now(),inputs={p:filehash(ROOT/p) for p in INPUTS},summaries=proof,
        approved=all(r['accepted'] for r in proof[-2:]),short_count=len(SHORTS),nominal_dt=.001,scheme='mixed',
        prepared={t:hashlib.sha256(template(t,.001,.96,'mixed').encode('ascii')).hexdigest() for t in [SRC,A]})
    put(HERE/'gate.json',data)
    log('gate',data['approved'],proof[-2:])
    return data
if __name__=='__main__':gate()
