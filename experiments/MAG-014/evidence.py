from plots import *
from restart import chosen,export,NEXT,TEST
from comsol_pair import PAIR
import subprocess
def optional(p):return read(p) if p.exists() else {}
def get_trials():
    return [v for p in sorted(TEST.glob('*.json')) if 'accepted' in (v:=read(p))]
def switch(frac,ratio):
    a=np.where(ratio>.01,frac,np.nan)
    mask=np.flatnonzero(np.isfinite(a))
    trans=np.flatnonzero(np.diff((a[mask]>.5).astype(int)))+1
    return a,mask[trans]
def phased(q,comsol=False):
    x=q['cm'][160:,0]
    p=np.diff(x[::10]).reshape(4,4).mean(0)
    d=(x[-1]-x[0])/4
    assert abs(d-p.sum())<1.e-8
    if comsol:total,low=q['data'][160:320,7:9].T
    else:
        v=q['length'][160:320]
        low=v[:,:8].sum(1);total=v.sum(1)
    a,sw=switch(low/np.maximum(total,1.e-16),q['ratio'][160:320])
    return dict(D=d,cycles=np.diff(x[::40]),P1=p[0],P2=p[1],P3=p[2],P4=p[3],mean_support=q['ratio'][160:320].mean(),
        below_1_pct=int((q['ratio'][160:320]<.01).sum()),below_10_pct=int((q['ratio'][160:320]<.1).sum()),
        switches=sw,switch_count=len(sw),share_50=low.sum()/max(total.sum(),1.e-15)),(x-x[0],a)
def pair_table():
    curve={};rows=[];stage=[]
    for t in [SRC,A]:
        q=load(OLD/'study'/'tracks'/(t+'.npz'))
        r,curve[t]=phased(q)
        np.testing.assert_allclose(r['D'],read(OLD/'study'/'runs'/(t+'.json'))['outputs'][0],rtol=1.e-10)
        rows.append(dict(id=t,solver='explicit',dt_ms=.024,accepted=True,**r))
    table('geometry_pair',[read(PAIR/(t+'_mesh.json')) for t in [SRC,A]])
    for p in sorted(PAIR.glob('*.json')):
        r=read(p)
        if 'state' in r:stage.append(r)
    if stage:table('native',stage)
    for level in ['standard','half','recheck']:
        for t in [SRC,A]:
            tag=level+'_'+t;s=optional(PAIR/(tag+'.json'))
            if s.get('state')=='done' and s.get('frames')==321:
                r,curve[tag]=phased(load(PAIR/(tag+'.npz')),True)
                np.testing.assert_allclose(r['D'],s['D'])
                rows.append(dict(id=t,solver='COMSOL',dt_ms=s['dt']*1000,accepted=s['valid'],**r))
    table('pair',rows);pairing(curve)
    return rows,stage
def verify():
    assert read(OUT/'queue_test.json')['ok']
    c=read(C/'source.json');lock=read(C/'sealed.json');y=read(C/'score.json');base=read(C/'freeze.json')
    assert y['D'] and not y['target_gate'] and not c['fallback']
    assert filehash(C/'sealed.json')==y['sealed'] and filehash(C/'model.npz')==c['model']==base['model']
    assert base['criterion']==filehash(C/'criterion.json') and base['decision']==filehash(C/'source.json')
    for k,h in c['code'].items():assert filehash(ROOT/k)==h
    for t in [A,TGT]:
        seal=read(C/(t+'.json'));assert base['at']<=seal['at']<=lock['at']<y['at']
        assert filehash(C/(t+'.npz'))==lock[t]
        assert sha(load(C/(t+'_graded.npz'))['M2'])==seal['direction']
    b=ledger()
    for k,v in PROTOCOL['max_cost'].items():
        assert b[k]<=v and abs(b[k]-sum(r['charged'] for r in b['items'] if r['kind']==k))<1.e-8
        for g in ['B','D','A']:
            assert sum(r['charged'] for r in b['items'] if r['group']==g and r['kind']==k)<=PROTOCOL['allocation'][g][k]+1.e-9
    assert not any(r['state']=='reserved' for r in b['items'])
    assert len([x for x in b['items'] if x['label'].endswith('_half')])<=1
    for p in (OUT/'adjoint').glob('*.json'):
        r=read(p);assert r['checkpoint_error']<=1.e-9 and r['replay_steps']==40000
    for p in (OUT/'design').glob('*.json'):fields(p.stem)
    assert filehash(OUT/'tracks'/(A+'.npz'))==filehash(OLD/'study'/'tracks'/(A+'.npz')) if (OUT/'tracks'/(A+'.npz')).exists() else True
    return b
def process(refresh=False):
    b=verify();table('cost',b['items'])
    rows=[];dif=[];parts=[];changes=[];movement=[];fd=[];tags=[]
    for j in ['B1','B2']:
        z=optional(PLAN/(j+'_fd.json'))
        if z:
            for i,k in enumerate(NAMES):
                fd.append(dict(step=j,output=k,predicted=z['predicted'][i],actual=z['actual'][i],relative=z['relative'][i],passed=k in z['verified'],
                    flipped=z['weak_flips'],plus=z['plus'][i],minus=z['minus'][i],held=read(PLAN/(j+'_pair.json'))['repair']['held']))
    table('finite_difference',fd)
    for t in get_trials():
        tag=t['id'];parent=t['parent'];p=read(PLAN/(tag+'.json'));r=result(tag)
        assert p['hashes']==hashes(fields(tag)[1]) and p['peak']<=.100000001
        assert p['source']==hashes(fields(parent)[1]) and (not p['body'] or p['hashes'][1:]==p['source'][1:])
        assert bool(r['ok'] and t['actual'][0]>.003)==t['accepted']
        assert p['at']<=next(x['start'] for x in b['items'] if x['label']==tag)
        pred=p['prediction'][0];g=optional(PLAN/'D_repaired.json')
        corr=next((a['after_repair'] for a in g.get('checks',[]) if a['tag']==tag),None)
        if p['body'] and corr is None and gradfile(A,'D').exists():
            corr=dot(grads(A,['D'])['D'],np.subtract(fields(tag)[1],fields(A)[1]))
        row=dict(id=tag,parent=parent,cost_F=sum(x['charged'] for x in b['items'] if x['label']==tag),base=p['baseline'][0],prediction=pred,repaired_linear=corr if p['body'] else pred,
            hard=t['hard'],accepted=t['accepted'],selected=chosen().get(tag,''),issues=t['issues'],guard=t['guard_crossed'],rms=p['rms'],peak=p['peak'],
            alpha=p['norm'],slope=p['derivative'][0],control_angle_deg=np.degrees(np.arccos(np.clip(p['control_cos'],-1,1))),
            correction=p['projection']['correction'],active=p['active'],repair=p['compensation'],repair_cos=p['signed_surface_cos'],repair_relative=p['surface_relative_repair'],
            q_linear=p.get('q_linear'),q_measured=p.get('q_measured'),q_relative=p.get('q_relative'),cores_equal=p['frozen_cores'])
        if 'outputs' in r:
            tags.append(tag)
            row.update(zip(NAMES,r['outputs']));row.update(gain=t['actual'][0],side=r['total_side'],cycles=r['cycles'],peak_roll=max(r['roll_peak']),
                        below10=r['below10'],below1=r['below1'],flight=r['flight_ms'],slip=r['abs_transverse_mm'])
            for i,k in enumerate(NAMES):
                dif.append(dict(id=tag,item=k,baseline=p['baseline'][i],pred_delta=p['prediction'][i] if i<len(p['prediction']) else None,
                    actual_delta=t['actual'][i],actual=r['outputs'][i],guard=GUARD[i] if i else None,active=k in p['active']))
        rows.append(row)
        for key,h in p['parts'].items():parts.append(dict(id=tag,part=key,**dict(zip(NAMES,h))))
        for i,(u,v) in enumerate(zip(fields(parent)[1],fields(tag)[1])):
            if p['body'] and i:continue
            pts,w=area_samples(u);d=surface_displacement(u,v,pts)
            changes.append(dict(id=tag,part=['shell','core1','core2'][i],**p['stats'][i],add_peak=d.max(),add_xyz=pts[d.argmax()],remove_peak=d.min(),remove_xyz=pts[d.argmin()],
                 out_linear=w@np.maximum(d,0),in_linear=w@np.minimum(d,0)))
    assert abs(read(PLAN/'D_M3.json')['rms']/read(PLAN/'D_M2.json')['rms']-1)<.05
    table('trials',rows);table('prediction',dif);table('parts',parts);table('boundaries',changes)
    for tag in [A]+tags:
        q=trajectory(tag);p,_=phased(q)
        assert abs(p['D']-result(tag)['outputs'][0])<1.e-10
        movement.append(dict(id=tag,**p))
    table('motion',movement)
    export()
    subprocess.run([sys.executable,'-B','restart.py','check'],cwd=ROOT,check=True)
    if not (FIG/'transfer.png').exists():discovery()
    pairs,native=pair_table()
    if tags:maps(tags)
    for prefix,file,caption in [('B','risk','风险修正'),('D','body','只改外壳')]:
        batch=[A]+[t for t in tags if t.startswith(prefix)]
        if len(batch)<2:continue
        traces(batch,file,caption+'    /    同一计分窗的轨迹、承载与相位贡献')
        vis.film([(x,x) for x in batch],file+'.gif',caption+'    /    ABS    同步 4–8 T    原比例 1×',refresh)
    return b,rows,movement,changes,pairs,native
if __name__=='__main__':process()

