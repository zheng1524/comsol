"""Bounded COMSOL-only centerline search, then one shared parent and two shape trials."""
import os,sys,msvcrt,time,traceback
from axis_eval18 import *
import workflow18 as W

def inside(p,margin=0):
    return all(lo+margin<=v<=hi-margin for v,(lo,hi) in zip(p,[A['bounds']['x'],A['bounds']['h']]))
def center_priority(r):
    if not r['usable']:return (-1,)
    # Speed is measured from the shorter cycle. Near 9 W, allow headroom for
    # the independent full-mesh solve, without changing the physical gate.
    return (int(r['positive'] and r['clean']),int(r['positive'] and r['aligned'] and r['millimeter']),
        int(r['positive'] and r['straight']),int(r['positive'] and r['aligned']),int(r['clean']),
        int(r['positive']),int(r['aligned']),int(r['repeatable']),int(r['peak']<=6.6),
        r['min_world']/(1+max(r['ratio']-1.25,0))-.003*r['drift']-.04*max(0,r['peak']-6.))
def suggest(pool):
    # Alternate rear/front. At most two adaptive moves per seed. Keeping the
    # X coordinate fixed tests whether a new height moderates the peak.
    seeds=list(map(tuple,A['seeds']))
    used=set(pool)
    todo=[]
    def add(p):
        if p in used or len(todo)>=2 or not inside(p,1):return
        if any(abs(x-p[0])+abs(h-p[1])<2 for x,h in used):return
        used.add(p);todo.append(p)
    tried=[p for p,r in pool.items() if tag(r['name'])]
    if len(tried)<4:
        for p in seeds[:2]:add(p)
    if len(tried)>=4:
        for p in seeds[2:4]:add(p)
    if todo:return todo,'paired front/rear probes, identical h and T'
    trials=[p for p in tried if pool[p]['solved'] and not any(k in pool[p]['fail'] for k in ('material','floor','tilt','flight','upright'))]
    def guide(p):
        m=pool[p]
        return (int(m['positive']),int(m['drift']<=A['drift_deg']),int(m['peak']<15),
                min(1.5,m['min_world'])/(1+abs(m['peak']-6)/8)-.01*m['swing'])
    ordered=sorted(trials,key=guide,reverse=True)
    broad=[p for p in seeds if p not in used]
    if len(tried) in (8,12) and broad:
        for p in broad:add(p)
    for x,h in ordered:
        if sum(px==x for px,ph in pool)>=3:continue
        m=pool[x,h]
        dh=round(np.clip(5*np.log(max(.2,m['peak'])/6.),-9,8))
        if m['peak']>9:dh=max(3,dh)
        elif m['peak']>6.7 and m['positive']:dh=max(2,dh)
        elif abs(dh)<2:dh=-2 if m['peak']<7 else 2
        add((x,h+dh))
        if len(todo)==2:break
    for p in broad:add(p)
    return todo,'probe neighboring strength at fixed X or a new radius'

def pick(data,focus=None):
    pool=by_place(data)
    n=sum(tag(name) for name in data)
    left=A['search_cap']-n
    assert left>=0
    checks=ranking(pool)
    done=next((g for g in checks if g['targets'] and g['positive'] and g['repeatable'] and g['peak']<=7.2),None)
    def end(g,why):
        return dict(level='H',center=g['center'],window=g,reason=why,batch=[['V01',A['root'],g['h'],g['x'],0,A['T']]])
    if done:return end(done,'stable forward five-point neighborhood with load headroom')
    if n>=12 and checks and checks[0]['positive'] and checks[0]['targets']:
        return end(checks[0],'measured forward window, repeatability and headroom reported separately')
    candidates=sorted([p for p,a in pool.items() if tag(a['name']) and a['usable'] and inside(p,1)],
                      key=lambda p:center_priority(pool[p]),reverse=True)
    def batch(pts,why,center=None):
        assert pts and left and len(set(pts))==len(pts) and not set(pts)&set(pool)
        return dict(level='L',focus=center,reason=why,
            batch=[[f'C{n+j:02d}',A['root'],h,x,0,A['T']] for j,(x,h) in enumerate(pts[:min(left,2)],1)])
    if focus:
        focus=tuple(focus);g=cross(pool,focus)
        if g['missing'] and left:
            return batch(g['missing'],'finish the four single-axis checks',focus)
    # Preserve room for a full second cross if the first does not transfer
    # across space. No test changes Z, root, clock or launch convention.
    for p in candidates:
        r=pool[p];g=cross(pool,p)
        if g['complete'] or len(g['missing'])>left:continue
        if not g['consistent'] and left>4:continue
        if r['positive'] and r['aligned'] and r['millimeter'] and g['consistent']:
            return batch(g['missing'],'check forward millimetre candidate',p)
        if n>=12 and (not checks or left<=4):
            return batch(g['missing'],'measure best remaining center at both offsets of h and X',p)
    if left>=2 and (n<16 or checks):
        pts,why=suggest(pool)
        if pts and (n<16 or not checks or not (checks[0]['positive'] and checks[0]['spatial'])):
            return batch(pts,why)
    if checks:
        return end(checks[0],'best measured usable cross; mark all shortfalls explicitly')
    if left:
        pts,why=suggest(pool)
        if pts:return batch(pts,why)
    # Even a counterexample deserves a complete record. A physically unsafe
    # placement is never used to claim direction control.
    centers=[g for g in windows(pool) if g['complete'] and pool[g['x'],g['h']]['usable']]
    if centers:
        best=max(centers,key=lambda g:center_priority(pool[g['x'],g['h']]))
        return end(best,'diagnostic only: usable center without robust neighborhood')
    return dict(level='end',reason='no physically admissible central motion with a measured cross',batch=[])

def ledger():
    # Each interrupted W05/W06 launch is charged once. Their prepared files
    # remain in the prior checkpoint as evidence and are never scheduled here.
    a=read(OUT/'pause_0935.json')
    assert a['interrupted_launches']==A['old']['interrupted']
    nL=A['old']['low']+a['interrupted_launches']
    nH=A['old']['high']
    assert nL+A['search_cap']==W.LIM['low'] and nH+A['high_cap']==W.LIM['high']
    assert A['branch_cap']==10+8+2*(W.LIM['attempts_per_branch']-1)
    # Scope the enlarged low launch limit to this explicitly resumed task.
    W.LIM.update(low=nL+A['search_cap']+A['branch_cap'],interrupted=a['interrupted_launches'],
                 shape_low=A['branch_cap'],centerline=True)
def high_parent(a):
    n,root,h,x,z,T=a['batch'][0]
    rig=W.placement(h,x,z,T)
    assert n=='V01' and z==0 and W.rec(a['center'])['rig']==rig
    W.once(W.PLAN/(n+'.json'),dict(name=n,role='parent',root=root,rig=rig,match=a['center']))
    W.status('axis_parent',id=n,match=a['center'])
    hi=W.point(n,root,rig,'H',8)
    lo=W.rec(a['center'])
    u,v=row(lo),row(hi)
    fine=bool(v['usable'] and v['aligned'] and v['positive']==u['positive'])
    both=bool(fine and u['positive'] and u['aligned'] and v['millimeter'] and
              v['repeatable'] and a['window']['qualified'])
    transfer=dict(low=u['name'],high=n,rank=1,x=bool(fine and u['positive']),both=both,
              reference_solved=v['solved'],high_flags=v['fail'],high_forward=v['positive'],
              high_full_mm=v['millimeter'],high_drift=v.get('drift'),high_stable=v['repeatable'],
              low_cross=a['window'],exploratory=not both,high_aligned=fine,
              reason=a['reason'],rule='entire six-cycle high parent vs measured X/h cross')
    put(OUT/'axis_transfer.json',transfer)
    return transfer
def execute(state):
    while state['current']['level']=='L':
        a=state['current']
        assert all(z==0 and root==A['root'] and T==A['T'] and inside((x,h)) for n,root,h,x,z,T in a['batch'])
        W.status('axis_screen',ids=[item[0] for item in a['batch']],why=a['reason'])
        W.fieldset(a['batch'])
        data=load_axis(verify=True)
        assert all(item[0] in data for item in a['batch'])
        state['history'].append(a)
        state['current']=pick(data,a.get('focus'))
        put(TRACK,state)
        W.deliver('field')
    if state['current']['level']=='end':
        W.deliver('final')
        W.status('axis_no_usable_center',why=state['current']['reason'])
        return
    if state['current']['level']=='H':
        a=state['current']
        transfer=high_parent(a)
        assert W.healthy(W.rec(transfer['low']))
        lock=W.freeze_parent(OUT/'lock.json',[transfer],[transfer])
        assert lock['base']==transfer['low'] and lock['ref']=='V01' and lock['rig']['z']==0
        state['history'].append(a)
        state['current']=dict(level='shape',center=lock['base'],parent='V01',exploratory=transfer['exploratory'])
        put(TRACK,state)
        W.deliver('parent')
    if state['current']['level']=='shape':
        lock=read(OUT/'lock.json')
        assert lock['base']==state['current']['center'] and lock['rig']['z']==0
        W.status('axis_frozen',id=lock['base'],reference=lock['ref'],exploratory=lock['transfer']['exploratory'])
        G=W.local_jac(lock)
        W.optimize(lock,G)
        state['history'].append(state['current'])
        state['current']=dict(level='final',center=lock['base'])
        put(TRACK,state)
    if state['current']['level']=='final':
        if not W.deliver('final'):
            W.status('axis_saved_pending_publication',reason='check local/delivery.log then rerun')
            return
        W.status('finished',id=state['current']['center'])
def run():
    assert __debug__ and os.name=='nt'
    if len(sys.argv)>2 and sys.argv[1]=='--after-first':
        try:
            p=W.psutil.Process(int(sys.argv[2]))
            if p.name().lower()=='python.exe' and any('first_axis.py' in x for x in p.cmdline()):
                p.wait()
        except W.psutil.NoSuchProcess:pass
    with (W.TMP/'controller.lock').open('a+b') as f:
        f.seek(0);msvcrt.locking(f.fileno(),msvcrt.LK_NBLCK,1)
        try:
            put(W.TMP/'controller.json',dict(pid=os.getpid(),time=W.stamp()))
            ledger()
            state=W.once(TRACK,dict(history=[],current=dict(level='L',batch=A['initial'],focus=None,
                reason='equal offsets fore/aft relative to the initial center of mass'),supersedes='height_plan.json'))
            execute(state)
        except Exception as e:
            traceback.print_exc()
            put(W.TMP/'axis_error.json',dict(time=W.stamp(),reason=str(e)[:220]))
            W.status('inspection_required',reason=str(e)[:220])
            raise
if __name__=='__main__':run()
