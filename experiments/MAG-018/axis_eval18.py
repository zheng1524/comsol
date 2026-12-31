"""Fore-aft / height search. Signed motion from raw COMSOL displacement summaries only."""
from height_eval18 import summarize, verify_trace, gap, BASE, OUT, read, put, np, sha, savecsv
A=read(BASE/'axis18.json')
TRACK=OUT/'axis_plan.json'
STEP=A['spacing_mm']
OFFSETS=[(0,-STEP),(0,STEP),(-STEP,0),(STEP,0)]
def tag(name):
    return len(name)>1 and name[0]=='C' and name[1:].isdigit()
def row(m):
    v=summarize(m)
    v.update(usable=False,straight=False,positive=False,aligned=False,clean=False,consistent_x=False)
    if not v['solved']:return v
    c=np.asarray(v['cycles'])
    X=c[:,[0,2]]
    ang=np.degrees(np.arctan2(abs(c[:,[1,3]]),abs(X)))
    # Keep the sign of X separate; a small absolute axis angle includes retreat.
    stable_x=bool((X>0).all() or (X<0).all())
    posture=v['max_heading']<=15 and abs(v['yaw_change'])<=10 and v['world_body_deg']<=12
    drift=float(ang.max())
    same=bool(stable_x and v['physical'] and posture)
    aligned=bool(same and drift<=A['drift_deg'])
    v.update(drift=drift,drift_by_cycle=ang,positive=bool((X>0).all()),consistent_x=stable_x,
        aligned=aligned,usable=same,straight=bool(aligned and v['repeatable']),
        clean=bool(aligned and v['candidate']),min_abs_X=float(abs(X).min()))
    return v
def load_axis(metrics=None,verify=False):
    if metrics is None:
        metrics={p.stem:read(p) for p in sorted((OUT/'metrics').glob('*.json')) if tag(p.stem) or p.stem in ('L11','L16','V01')}
    data={}
    for name,m in metrics.items():
        if not (tag(name) or name in ('L11','L16','V01')):continue
        rig=m['rig']
        assert rig==dict(h=rig['h'],x=rig['x'],z=0,T=A['T'],boot=A['phase'],Br=1.22,radius=25.,rotation='CW +Z view')
        assert m['root']==A['root'] and m['level']==('H' if name=='V01' else 'L')
        v=row(m)
        if verify:
            verify_trace(v)
            native=read(OUT/'native'/(name+'.json'))
            ref=read(OUT/'native'/('H11.json' if v['level']=='H' else 'L16.json'))
            assert native['spec']['rig']==rig
            for k in ('hashes','pose','step_ms','readout_ms','end_ms','level','solver','root'):
                assert native['spec'][k]==ref['spec'][k]
            assert native['meta']['tb']==ref['meta']['tb']
        data[name]=v
    return data
def by_place(data):
    lo=[r for r in data.values() if r['level']=='L']
    out={(r['x'],r['h']):r for r in lo}
    assert len(out)==len(lo)
    return out
def compare(a,b):
    if b is None:return dict(case=None,observed=False,smooth=False)
    o=dict(case=b['name'],observed=True,smooth=False)
    if not a['solved'] or not b['solved']:return o
    frac=np.max(abs(np.array(b['world'])/np.maximum(a['world'],1.e-12)-1))
    ang=max(np.max(gap(a[k],b[k])) for k in ('aw','ab'))
    o.update(fraction=float(frac),degrees=float(ang),smooth=bool(frac<=A['neighbor_rel'] and ang<=A['neighbor_deg']))
    return o
def cross(pool,point):
    x,h=point;a=pool[point]
    pts=[(x+i,h+j) for i,j in OFFSETS]
    tests=[dict(x=u,h=v,**compare(a,pool.get((u,v)))) for u,v in pts]
    group=[a]+[pool[p] for p in pts if p in pool]
    solved=all(t['solved'] for t in group)
    complete=len(group)==5
    smooth=complete and all(t['smooth'] for t in tests)
    usable=all(t['usable'] and t['positive']==a['positive'] for t in group)
    aligned=usable and all(t['aligned'] for t in group)
    mm=all(t['millimeter'] for t in group)
    d=dict(center=a['name'],x=x,h=h,neighbors=tests,tested=len(group)-1,
       missing=[p for p in pts if p not in pool],complete=complete,positive=bool(usable and a['positive']),
       usable=usable,aligned=aligned,spatial=smooth,mm=bool(mm and complete),
       targets=bool(smooth and mm and aligned),qualified=bool(smooth and mm and aligned and all(t['repeatable'] for t in group)),
       max_fraction=max([t['fraction'] for t in tests if 'fraction' in t],default=None),
       max_angle=max([t['degrees'] for t in tests if 'degrees' in t],default=None),
       consistent=bool(usable and all(t['smooth'] for t in tests if t['observed'])),
       repeatable=all(t['repeatable'] for t in group))
    if solved:
        d.update(minimum=min(t['min_world'] for t in group),drift=max(t['drift'] for t in group),
           peak=max(t['peak'] for t in group),max_ratio=max(t['ratio'] for t in group))
    return d
def priority(g):
    # Prefer verified positive steps for A and B. A negative X remains signed.
    return (int(g['targets'] and g['positive']),int(g['qualified'] and g['positive']),
            int(g['positive'] and g['aligned'] and g['spatial']),int(g['targets']),
            int(g['positive'] and g['aligned']),int(g['positive'] and g['spatial']),
            int(g['aligned'] and g['spatial']),int(g['positive']),int(g['aligned']),
            int(g['repeatable']),int(g['spatial']),int(g['peak']<=6.6),
            g['minimum']/(1.+max(0.,g['max_ratio']-1.25))-.002*g['drift']-.03*max(g['peak']-6.,0))
def windows(pool):
    return [cross(pool,p) for p in pool if tag(pool[p]['name'])]
def ranking(pool):
    valid=[g for g in windows(pool) if g['complete'] and g['usable']]
    return sorted(valid,key=priority,reverse=True)
def audit_table(data):
    pool=by_place(data)
    allwindows=windows(pool)
    ordered=ranking(pool)
    put(OUT/'axis_neighbors.json',dict(tested=allwindows,rank=[g['center'] for g in ordered]))
    report=[];cycles=[]
    for r in data.values():
        keys=['name','level','x','h','z','T','solved','physical','min_world','min_abs_X','X','Z','bx','bz','drift',
              'yaw_change','max_heading','swing','ratio','roll','peak','positive','aligned','millimeter','repeatable','clean','strict_internal']
        report.append({**{('source_'+k if k in ('x','z') else k):r.get(k,'') for k in keys},'flags':','.join(r['fail'])})
        if not r['solved']:continue
        for j,(X,Z,x,z) in enumerate(r['cycles']):
            cycles.append(dict(case=r['name'],period=j+1,X=X,Z=Z,body_X=x,body_Z=z,world_net=r['world'][j],body_net=r['body'][j],
                world_deg=r['aw'][j],body_deg=r['ab'][j],drift_deg_world=r['drift_by_cycle'][j][0],drift_deg_body=r['drift_by_cycle'][j][1]))
    if report:savecsv(OUT/'axis_cases.csv',report)
    if cycles:savecsv(OUT/'axis_cycles.csv',cycles)
    return ordered
