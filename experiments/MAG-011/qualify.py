"""When both ranked rounds yield zero starts, finish the finite, preselected 4T pool once."""
from eligible import lock_starts
from runs import *
def main():
    first=lock_starts()
    fn=OUT/'qualified.json'
    if fn.exists():return read(fn)['selected']
    ranks=read(OUT/'representatives.json')
    prior=read(OUT/'starts.json')
    pool={k:sorted(r.get('rank',{}),key=lambda t:sum(r['rank'][t])) for k,r in ranks.items()}
    candidates=[t for group in pool.values() for t in group if not (OUT/'runs'/(t+'.json')).exists()]
    extra=[] if first else candidates
    if not first:
        assert len(extra)<=3
        parallel(lambda t:run(t,design(t),8,t+'_pre'),extra,2)
    selected=dict(first)
    checks=dict(prior['certificates'])
    if not first:
        for k,seq in pool.items():
            for t in seq:
                if not result(t)['valid']:continue
                d=design(t)
                check=inspect(fields_of(d),d['spec']['bay'],True)
                checks[t]=check
                if check['feasible']:
                    selected[k]=t
                    break
    put(fn,dict(selected=selected,order=pool,certificates=checks,locked=now(),
             policy='Use remaining 4T passers only when both primary and fallback groups are empty. Fixed ranks. No resampling.'))
    log('qualified',selected)
    return selected
if __name__=='__main__':
    a=main()
    if 'reverse' in sys.argv:parallel(reverse,list(a.values())[:2],2)
