"""Recheck completed full-grid logs with rounded time columns, without dispatching COMSOL."""
from observe18 import *
from axis_eval18 import row
import step_audit
import unicodedata

OUT_STEPS=OUT/'fine_review'

def export_ledger(name,raw,strict):
    rows=[];cols=strict['evidence']['first_header']['columns']
    for i,s in enumerate(raw):
        if s.lstrip().startswith('M17 SOLVED '):break
        if len(s)>2048:continue
        f=unicodedata.normalize('NFKC',s).strip().replace('|',' ').split()
        if len(f)<9 or not f[0].isdigit() or int(f[0])==0:continue
        try:r=step_audit._record(f,cols,i+1)
        except (ValueError,IndexError):continue
        rows.append(r)
    assert len(rows)==strict['evidence']['records']
    return rows

def compare_parent(m):
    v=row(m);o=read(OUT/'axis_transfer.json')
    assert o['high']==m['name']
    u=row(read(MET/(o['low']+'.json')))
    fine=bool(v['usable'] and v['aligned'] and v['positive']==u['positive'])
    both=bool(fine and u['positive'] and u['aligned'] and v['millimeter'] and v['repeatable'] and o['low_cross']['qualified'])
    o.update(reference_solved=True,high_flags=v['fail'],high_forward=v['positive'],high_full_mm=v['millimeter'],
             high_drift=v['drift'],high_stable=v['repeatable'],high_aligned=fine,x=bool(fine and u['positive']),
             both=both,exploratory=not both,review='fine_review/V01.json',lock_preserved=True)
    put(OUT/'axis_transfer.json',o)

def recheck(name):
    path=MET/(name+'.json')
    if not path.is_file():return
    m=read(path)
    if m['level']!='H' or not (JOB/name/'batch.log').is_file():return
    if m['solved'] and m.get('recovery',{}).get('method')!='quarter_cascade_counter_crosscheck':return
    if not m['solved'] and m['fail']!=['step_audit']:return
    if (OUT_STEPS/(name+'.json')).exists() and m['solved']:return
    w,n,log,raw=loadlog(name)
    end=n['spec']['end_ms'];strict=inspect_steps(raw,end)
    review=recovery(raw,strict,end)
    if review.get('method')!='quarter_cascade_counter_crosscheck':return
    assert not log['rc'] and sum(s.startswith('M17 DONE ') for s in raw)==1
    counts={k:sum(s.startswith('M17 '+k+' ') for s in raw) for k in ['MAG','NODE','DATA']}
    assert all(v==end+1 for v in counts.values())
    rows=export_ledger(name,raw,strict)
    assert validate_substeps(rows,end)
    OUT_STEPS.mkdir(exist_ok=True)
    prev=OUT_STEPS/(name+'_original.json')
    if not m['solved'] and not prev.exists():put(prev,m)
    if name=='V01' and not (OUT_STEPS/'transfer_original.json').exists():
        put(OUT_STEPS/'transfer_original.json',read(OUT/'axis_transfer.json'))
    current=audit(name,force=True) if not m['solved'] else m
    assert current['solved'] and current['timing']==log and not current['strict_internal_steps']
    t=0.;values=[]
    for r in rows:
        t+=r['dt_ms']
        values.append(dict(step=r['step'],printed_ms=r['t_ms'],dt_ms=r['dt_ms'],cumulative_ms=t,
                           absolute_error_ms=abs(t-r['t_ms']),tfail=r['tfail'],nlfail=r['nlfail'],line=r['line']))
    dest=OUT_STEPS/(name+'.csv')
    savecsv(dest,values)
    put(OUT_STEPS/(name+'.json'),dict(case=name,source=log['log_sha'],counts=counts,original_strict_check=strict['reason'],
        audit=current['recovery'],steps_sha=sha(dest),trajectory_sha=current['trace_sha'],physics_fail=current['fail'],
        use='Retimed exploratory evidence only. Original input, solution, screening thresholds and design lock unchanged.'))
    if name=='V01':compare_parent(current)
    print(name,counts,'full cycles',current['full']['cycles'],'peak',current['peak'],'fail',current['fail'],flush=True)
def refresh():
    for name in ('V01','HA','HB'):recheck(name)
if __name__=='__main__':refresh()
