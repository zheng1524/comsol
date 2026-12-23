"""Lock at most one 8T initial state per K. No ranking on stride."""
from runs import *

def lock_starts():
    fn=OUT/'starts.json'
    if fn.exists():return read(fn)['selected']
    first=read(OUT/'initial.json')
    ranks=read(OUT/'representatives.json')
    extra={}
    for k,r in ranks.items():
        if k in first or not r['tag']:continue
        # A 4T screen may still overturn after 4T. Use the immediately following
        # rank at most once, with the same physical checks, no selection by J.
        assert not result(r['tag'])['valid']
        options=[t for t in r['rank'] if t!=r['tag']]
        if options:
            extra[k]=min(options,key=lambda t:sum(r['rank'][t]))
    def extend(t):return run(t,design(t),8,t+'_pre')
    parallel(extend,list(extra.values()),2)
    selected=dict(first)
    for k,t in extra.items():
        if result(t)['valid']:selected[k]=t
    checks={}
    for k,t in selected.copy().items():
        d=design(t)
        checks[k]=inspect(fields_of(d),d['spec']['bay'],True)
        if not checks[k]['feasible']:del selected[k]
    put(fn,dict(selected=selected,primary=first,substitutions=extra,certificates=checks,locked=now()))
    log('starts locked',selected)
    return selected
if __name__=='__main__':
    a=lock_starts()
    if 'reverse' in sys.argv:
        first=read(OUT/'initial.json')
        missing=[t for t in a.values() if t not in list(first.values())[:2]]
        parallel(reverse,missing,1)
