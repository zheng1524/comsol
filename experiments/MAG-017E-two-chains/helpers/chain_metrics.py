"""Offline diagnostics only. Feed verified, comparable original forward results.
These functions never certify a design, pick an initial shape or run COMSOL.
"""
import math

def repair_progress(old_failed, new_failed, old_severity, new_severity):
    """A necessary raw progress check, not complete acceptance.
    Inputs are sets of failed MOTION predicates after excluding HOLD, with one
    named nonnegative normalized continuous excess per old violation. Map a
    resolved violation to zero. Split compound flags and check raw guards too.
    No boolean failure magnitudes. Audit before any use.
    """
    old=set(old_failed);new=set(new_failed)
    if not old or not all(isinstance(x,str) and x for x in old|new):
        raise ValueError('only a genuine old motion violation can be repaired')
    if new-old:return dict(progress=False,reason='new failure',added=sorted(new-old))
    if old!=set(old_severity) or old!=set(new_severity):
        raise ValueError('incomplete severity map')
    for values,failed in ((old_severity,old),(new_severity,new)):
        for k,v in values.items():
            if (isinstance(v,bool) or type(v).__name__ in ('bool','bool_') or
                    not math.isfinite(v) or v<0 or ((v>0)!=(k in failed))):
                raise ValueError('need a continuous positive excess exactly for each remaining failure')
    a=max(old_severity.values());b=max(new_severity.values())
    worse=sorted(k for k in old if new_severity[k]>old_severity[k])
    return dict(progress=not worse and b<a,worsened=worse,raw_drop=a-b,
                old_worst=a,new_worst=b,unresolved=sorted(new))

def effects(s00,s10,s01,s11):
    """Four independent scores in mm. First digit shape, second magnetization.
    Both 0/1 levels must use same geometry/angle identifiers across contrasts.
    Evaluate eligibility and interactions separately. No score imputation.
    """
    vals=(s00,s10,s01,s11)
    if any(v is None or isinstance(v,bool) or not math.isfinite(v) for v in vals):
        raise ValueError('missing or invalid corner')
    a,b,c,d=map(float,vals)
    return dict(total_mm=d-a,shape_at_old_angles_mm=b-a,angle_at_old_shape_mm=c-a,
                interaction_mm=d-b-c+a,shape_at_new_angles_mm=d-c,angle_at_new_shape_mm=d-b,
                symmetric_shape_mm=.5*((b-a)+(d-c)),symmetric_angle_mm=.5*((c-a)+(d-b)))
