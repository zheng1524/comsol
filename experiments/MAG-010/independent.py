"""Thinner surface spacing, connected phases, bridges and open port from 009's independent audit."""
from lab import *
import solid_audit

def verify_design(tag,name):
    out=OUT/'solids'/f'{tag}.json'
    if out.exists():return read(out)
    t=time.perf_counter()
    if (OLD/'designs'/(tag+'.json')).exists():
        s=read(OLD/'solids.json')['checks'][tag]
        s.update(reused=True)
    else:
        solid_audit.OUT=OUT
        s=solid_audit.examine(name,tag)
        s.update(seconds=time.perf_counter()-t,reused=False)
    put(out,s)
    log('solid',tag,s['spans_0p145_mm'],min(s['clearance']))
    return s

def available():
    for t in ('cores_pos','cores_neg','contact_pos','contact_neg'):
        if path(t).exists():verify_design(t,'U0')
    for p in sorted((OUT/'updates').glob('*.json')):
        r=read(p)
        if r['J'] is not None:verify_design(r['tag'],r['tag'].split('_')[0])
    for t in ('U0_0','U0_1','U0_2','U0_3','H12p_0','H12p_1'):
        verify_design(t,t.split('_')[0])

if __name__=='__main__':
    if '--follow' in sys.argv:
        while not (OUT/'selected.json').exists() and not (OUT/'hold.json').exists():
            available()
            time.sleep(20)
    available()
