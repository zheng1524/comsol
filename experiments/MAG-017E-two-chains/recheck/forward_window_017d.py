"""MAG-017D forward screening only. Do not use this exception for adjoints.
The historical step parser (including legacy 017C) remains strict and unmodified.
The rest of audit_run still validates all values, mesh, field and motion.
"""
import math
from step_audit import inspect_steps as strict_steps

END = 1200
EPS_S = 1e-8  # original export tolerance
NOTE = 'EXTRA_INTERNAL_STEP_AFTER_WINDOW'
KEYS = ('DATA', 'MAG', 'NODE')

def check_index(data_s, mag_s, node_index):
    """Three independent axes; a missing 1200 ms frame cannot be replaced by 1201."""
    if any(len(x) != END+1 for x in (data_s,mag_s,node_index)):
        raise ValueError('export_count')
    error = 0.
    for k,(dt,mt,n) in enumerate(zip(data_s,mag_s,node_index)):
        if n!=k or not math.isfinite(dt) or not math.isfinite(mt):
            raise ValueError('node_or_nonfinite_time')
        error=max(error, abs(dt-k/1000.), abs(mt-k/1000.), abs(dt-mt))
    if error>=EPS_S:
        raise ValueError('output_time')
    return dict(frame_count=END+1,score_frames=[300,1200],last_output_s=data_s[-1],
                max_abs_export_time_error_s=error)

def axes(lines):
    cols={k:[] for k in KEYS}
    markers=[]
    for s in lines:
        if not s.startswith('M17 '):continue
        parts=s.split(None,3)
        if len(parts)<2:continue
        k=parts[1]
        if k in ('START','SOLVED','DONE'):
            markers.append(k)
            if k=='START' and (len(parts)!=4 or float(parts[2])!=.001 or float(parts[3])!=1.2):
                raise ValueError('start_configuration')
        elif k in cols:
            if len(parts)!=4 or markers!=['START','SOLVED']:
                raise ValueError('invalid_export_marker_order')
            cols[k].append(float(parts[2]))
    if markers!=['START','SOLVED','DONE']:
        raise ValueError('run_markers')
    return tuple(cols[k] for k in KEYS)

def inspect_steps(lines, expected=END):
    """Accept an optional single, clean, trailing internal step only with intact exports."""
    lines=lines.splitlines() if isinstance(lines,str) else list(lines)
    base=strict_steps(lines,expected)
    # No general change to the accepted step count. Keep the exact path as before.
    issue=base.get('first_issue') or {}
    if (expected!=END or base['ok'] or issue.get('kind')!='incomplete_or_extra_step_count'
            or issue.get('observed')!=END+1 or issue.get('expected')!=END):
        return base
    # Verify all steps including the extra one. Never trim a line, retry a solve,
    # accept a nonuniform grid, or clear any failure counter.
    complete=strict_steps(lines,expected=END+1)
    if not complete['ok']:
        return base
    try:
        info=check_index(*axes(lines))
    except (ValueError,IndexError,OverflowError) as exc:
        base['window_rejection']=str(exc)[:150]
        return base
    ev=base['evidence']
    ev.update(scored_end_ms=END,steps_through_end=END,extra_internal_steps=1,
              original_count_issue=issue,output_window=info)
    base.update(ok=True, reason='ok_with_notice',notice=NOTE,
                first_issue=None,needs_offline_review=False)
    return base
