"""Compact COMSOL solver history. Failed time attempts are not solution frames."""
from comsol_pair import rawlogs, PAIR, LOC, read, filehash
from landing_gate import HERE, SHORTS
import re

def trace(name):
    home = HERE if name != 'standard_3163_019' else PAIR
    rec = read(home/(name+'.json'))
    folder = LOC/name
    raw = rawlogs(folder)
    steps = []
    for t in raw:
        if not re.match(r'^ *[1-9]\d* +\d+[.]', t):
            continue
        fields = t.replace(' out ', ' ').split()
        if len(fields) != 11 or not fields[8].isdigit():
            continue
        steps.append((int(fields[0]), float(fields[1]), float(fields[2]), int(fields[8])))
    completed = any(t.startswith('M14 DONE ') for t in raw)
    stopped = (HERE/(name+'_stop.json')).exists()
    info = dict(id=name, tag=rec['tag'], outcome='operator_stop' if stopped else rec['state'],
                completed=completed, nominal_dt_ms=1e3*rec['dt'], requested_ms=1e3*rec['end'],
                compile_s=rec.get('compile',{}).get('seconds'), batch_s=rec.get('batch',{}).get('seconds'),
                log_sha256=filehash(folder/'batch.log'))
    if steps:
        last = steps[-1]
        reduced = [x for x in steps if x[2] < rec['dt']*(1-1e-7)]
        info.update(last_step=last[0], last_logged_time_ms=1e3*last[1], min_logged_dt_ms=min(x[2] for x in steps)*1000,
                    max_logged_dt_ms=max(x[2] for x in steps)*1000,
                    reduced_lines=len(reduced),
                    reduced_at_ms=[round(x[1]*1000,7) for x in reduced],
                    reduced_dt_ms=[round(x[2]*1000,9) for x in reduced],
                    nl_failures=last[3], consecutive=[x[0] for x in steps]==list(range(1,last[0]+1)))
    return info

def traces():
    names = ['standard_3163_019', *SHORTS, 'recheck_3163_019', 'recheck_3163_019_A']
    return [trace(n) for n in names]

if __name__ == '__main__':
    for r in traces():
        print(r['id'],r['outcome'],r.get('last_step'),r.get('min_logged_dt_ms'),r.get('nl_failures'))
