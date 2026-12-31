"""Continuation for the user's stable, millimetre-scale working-distance objective.
Use the existing native solver wrappers and the original MAG-018 launch ledger.
"""
import os,sys,time,traceback,msvcrt
import workflow18 as W
from height_eval18 import *
TRACK=OUT/'height_plan.json'
def move(axis,sgn,k,h):
    u=list(k)
    if axis=='h':h+=sgn
    else:u[{'x':1,'z':2}[axis]]+=sgn
    return tuple(u),h
def comparison(a,b):
    if not a or not b:return dict(measured=False,qualified=False)
    if not a['solved'] or not b['solved']:return dict(measured=True,qualified=False)
    d=np.abs(np.array(b['world'])/np.maximum(a['world'],1.e-12)-1).max()
    t=max(gap(a[c],b[c]).max() for c in ['aw','ab'])
    return dict(measured=True,dist_fraction=d,angle_deg=t,qualified=bool(a['candidate'] and b['candidate'] and d<=OPT['spatial_fraction'] and t<=OPT['max_angle_deg']))
def around(pool,key):
    k,h=key
    ctr=pool[key]
    out=[]
    for axis in ('h','x','z'):
        for sign in (-1,1):
            point=move(axis,sign,k,h)
            other=pool.get(point)
            out.append(dict(axis=axis,delta=sign,case=other['name'] if other else None,**comparison(ctr,other)))
    return dict(center=ctr['name'],neighbors=out,tested=sum(t['measured'] for t in out),
                passes=sum(t['qualified'] for t in out),qualified=all(t['qualified'] for t in out))
def margin(a):
    if not a['solved'] or not a['physical']:return -1000.
    # This prioritises margin to the thresholds, not the peak excursion.
    return (10.*a['candidate']+2.*a['repeatable']+min(a['min_world'],1.65)
        -.020*a['swing']-.035*a['peak']-.017*abs(a['yaw_change'])-.3*max(0,a['ratio']-1))
def vertical(pool):
    return sorted([key for key in pool if (r:=region(pool,*key)) and r['qualified']],
        key=lambda key:(around(pool,key)['qualified'],min(margin(pool[(key[0],key[1]+i)]) for i in (-1,0,1))),reverse=True)
def consider(low,high,count):
    """Return at most two new low grid points, with deterministic tie breaks."""
    used=set(low);suggestions=[]
    def add(pt):
        if (pt not in used and len(suggestions)<2 and OPT['range'][0]<=pt[1]<=OPT['range'][1]):
            suggestions.append(pt);used.add(pt)
    def pair(k,h):
        add((k,h-1));add((k,h+1))
    # Complete h +/-1 at the stronger member of the first two probes, even
    # if short of target. This measures local sensitivity directly.
    early=[key for key,v in low.items() if v['name'] in ('W01','W02')]
    if len(early)==2:
        key=max(early,key=lambda u:margin(low[u]))
        pair(*key)
        if suggestions:return suggestions,'first paired height bracket'
        # W01 and W02 each cleared the distance floor with both cycles.
        # Retain both spreads even when one heading flag is marginal.
        for probe in early:
            if low[probe]['physical'] and low[probe]['millimeter']:
                pair(*probe)
                if suggestions:return suggestions,'measure second offset with the same matched height bracket'
    # Bracket every viable center unless a known neighbor has already failed.
    ranked=sorted([p for p,a in low.items() if a['name'].startswith('W') and a['solved']],
        key=lambda p:margin(low[p]),reverse=True)
    for k,h in ranked:
        v=low[(k,h)]
        if not v['candidate'] or (k,h) in high:continue
        neighbors=[low.get((k,h+d)) for d in [-1,1]]
        if any(o and not comparison(v,o)['qualified'] for o in neighbors):continue
        pair(k,h)
        if len(suggestions)==2:return suggestions,'bracket qualifying center'
    if suggestions:return suggestions,'complete measured neighborhood'
    # Narrow a near miss on a smooth branch, at most six tests on the same lane.
    # Do not preferentially chase high speeds on an unstable branch.
    for k,h in ranked:
        v=low[k,h];same=[(q,b) for (l,q),b in low.items() if l==k]
        if len(same)>=6 or not v['repeatable'] or not .82<=v['min_world']<1. or v['peak']>7.5:continue
        below=[b for q,b in same if q<h and (not b['repeatable'] or b['min_world']<v['min_world'] or b['candidate'])]
        if below:continue
        if any(b['candidate'] for q,b in same):continue
        add((k,h-1))
        if len(suggestions)==2:return suggestions,'move one mm toward stronger response'
    # Vary position or period between families, never inside a height triplet.
    for root,x,z,T,h in OPT['backups']:
        if count>=22:break
        add(((root,x,z,T),h))
        if len(suggestions)==2:break
    if suggestions:return suggestions,'new placement or period and near-miss probes'
    # Favor repeatability when using the last paired places.
    for key in ranked:
        v=low[key]
        if not v['repeatable'] or v['min_world']<.75:continue
        k,h=key
        if len([1 for l,q in low if k==l])>=6:continue
        pair(k,h)
        if len(suggestions)==2:break
    return suggestions,'last local brackets'
def next_action(data):
    low=index(data,'L');high=index(data,'H')
    count=sum(n.startswith('W') for n in data)
    nh=sum(n.startswith('V') for n in data)
    paused=OUT/'pause_0935.json'
    interrupted=read(paused)['interrupted_launches'] if paused.is_file() else 0
    free=OPT['max_low_new']-count-interrupted;slots=OPT['max_high_new']-nh
    candidates=vertical(low)
    checked=vertical(high)
    if checked:return 'end',[],'six-cycle height window verified'
    # Respect the two measurement commitments before new timing/position scans.
    if 4<=count<6 and free>=2:
        for kk,rr in low.items():
            if rr['name'] in ('W01','W02') and rr['physical'] and rr['millimeter']:
                todo=[(kk[0],kk[1]+dh) for dh in (-1,1) if (kk[0],kk[1]+dh) not in low]
                if todo:return 'L',todo,'matched height bracket at second offset'
    # First assess the full time history at the center of a triple. Only a
    # qualified center merits two separate 6-cycle height-neighbor checks.
    for key in candidates:
        if key in high and not high[key]['candidate']:continue
        k,h=key;seen=[high.get((k,h+d)) for d in (-1,1)]
        if any(v and (not v['candidate'] or (key in high and not comparison(high[key],v)['qualified'])) for v in seen):continue
        if free>0:
            for axis in ('x','z'):
                pts=[move(axis,sg,k,h) for sg in [-1,1] if move(axis,sg,k,h) not in low]
                if pts:return 'L',pts[:free],'test horizontal '+axis+' sensitivity at '+low[key]['name']
        if slots>0:
            if key not in high:return 'H',[key],'six-cycle center after short-screen bracket'
            if around(low,key)['qualified'] or not any(k2 not in high for k2 in candidates):
                for dh in (-1,1):
                    if (k,h+dh) not in high:return 'H',[(k,h+dh)],'six-cycle adjacent height'
    if slots<=0:return 'end',[],'full-mesh budget spent'
    if free<=0:return 'end',[],'low-mesh budget spent'
    pts,why=consider(low,high,count)
    if not pts:return 'end',[],'no remaining informative bracket'
    return 'L',pts[:free],why
def create_action(state,data):
    level,pts,why=next_action(data)
    batch=[]
    prefix='W' if level=='L' else 'V'
    start=sum(n.startswith(prefix) for n in data)
    for j,((root,x,z,T),h) in enumerate(pts):
        n=f'{prefix}{start+1+j:02d}'
        assert n not in data
        batch.append([n,root,h,x,z,T])
    return dict(level=level,reason=why,batch=batch)
def execute(item):
    level=item['level']
    if level=='L':
        W.status('distance_screen',ids=[a[0] for a in item['batch']],why=item['reason'])
        W.fieldset(item['batch'])
    elif level=='H':
        ((n,root,h,x,z,T),)=item['batch']
        W.status('distance_full',id=n,why=item['reason'])
        rig=W.placement(h,x,z,T)
        W.once(W.PLAN/(n+'.json'),dict(name=n,role='field',rig=rig,root=root))
        W.point(n,root,rig,'H',8)
    else:raise ValueError(level)
def control():
    if (BASE/'axis18.json').exists() and read(BASE/'axis18.json').get('mode')=='centerline':
        raise RuntimeError('Offset search superseded. Run axis18.py to resume on the centerline.')
    assert OPT['mode']=='working_height'
    assert not (OUT/'lock.json').exists() and not (OUT/'branch_A.json').exists()
    state=read(TRACK) if TRACK.exists() else dict(history=[],finished=False,
        current=dict(level='L',reason='same A as L15, nearer, two offsets',batch=OPT['initial']))
    put(TRACK,state)
    while not state['finished']:
        a=state['current']
        execute(a)
        data=load_scores()
        assert all(n[0] in data for n in a['batch'])
        assert sum(q['level']=='L' for q in data.values())<=OPT['total_cap']['L']
        assert sum(q['level']=='H' for q in data.values())<=OPT['total_cap']['H']
        state['history'].append(a)
        state['current']=create_action(state,data)
        state['finished']=state['current']['level']=='end'
        put(TRACK,state)
        W.deliver('final' if state['finished'] else ('parent' if a['level']=='H' else 'field'))
    W.status('distance_finished',reason=state['current']['reason'])
def run_height():
    assert __debug__ and os.name=='nt'
    with (TMP/'controller.lock').open('a+b') as f:
        f.seek(0);msvcrt.locking(f.fileno(),msvcrt.LK_NBLCK,1)
        try:
            put(TMP/'controller.json',dict(pid=os.getpid(),time=W.stamp()))
            # A one-off first-pair launcher may already have workers and the
            # callback that audits their exits. Do not race that callback.
            if len(sys.argv)>2 and sys.argv[1]=='--takeover':
                try:
                    p=W.psutil.Process(int(sys.argv[2]))
                    if p.name().lower()=='python.exe' and any('first_distance.py' in x for x in p.cmdline()):
                        W.status('distance_screen',ids=['W01','W02'])
                        p.wait()
                except W.psutil.NoSuchProcess:pass
            control()
        except Exception as e:
            traceback.print_exc()
            put(TMP/'height_error.json',dict(time=W.stamp(),reason=str(e)[:180]))
            W.status('inspection_required',reason=str(e)[:180])
            raise
if __name__=='__main__':run_height()
