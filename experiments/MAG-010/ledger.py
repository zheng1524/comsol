"""One slot is one checkpointed reverse plus one full candidate integration, cached or new."""
from lab import *
from search10 import prior,RULE
from compare import csvout,hard_y
from propose import groups,surface
from tangent import displacement
from boundary import component_xyz,skin

def actual_peak(name,start,end):
    """Sample the two actual designs at corresponding points, after all projections."""
    g=SEEDS[name]
    ref,_,_,_,_,_,mesh,_,corners=surface(name)
    def geometry(tag):
        q=params(tag)
        c,R,_=bay(g,q['pose'])
        return (skin(g,ref,q['body']),component_xyz(g,0,q['plus'],mesh),
                component_xyz(g,1,q['minus'],mesh),corners@R.T+c)
    return max(np.linalg.norm(a-b,axis=1).max() for a,b in zip(geometry(start),geometry(end)))

def rows10(partial=False):
    rows=[]
    for name in ('U0','H12p'):
        for arm in ('A','B'):
            base=name+'_0'
            charged=set()
            for k in range(1,5):
                fn=prior(name,arm,k)
                if partial and not fn.exists():break
                rr=read(fn)
                assert base==rr['base']
                tag=rr['tag']
                x=np.array(rr['actual'])
                ds={}
                for group,ix in groups(name).items():
                    u=np.zeros_like(x);u[ix]=x[ix]
                    ds[group+'_peak_mm']=max(abs(np.concatenate(displacement(name,u))))
                reused=fn.parent.parent==OLD
                calculated=rr['J'] is not None
                metric=rr.get('certificate')
                fr=read(path(tag)) if calculated else {}
                has_gradient=(OUT/'gradients'/(base+'_'+arm+'.json')).exists()
                if reused:
                    gr=read(OLD/'gradients'/(base+'.json'))
                elif not has_gradient or base in charged:gr={}
                else:gr=read(OUT/'gradients'/(base+'_'+arm+'.json'))
                charged.add(base)
                origin=sections(xcm(base))
                val=sections(xcm(tag)) if calculated else None
                if rr['accept']:base=tag
                hard=OUT/'solids'/(tag+'.json')
                q=read(hard) if hard.exists() else {}
                rows.append(dict(seed=name,arm=arm,slot=k,trial=tag,base=rr['base'],decision=rr['reason'],
                    accepted=rr['accept'],best_tag=base,best_J=score(base),trial_J=rr['J'],
                    F=val[0] if calculated else None,R=val[1] if calculated else None,
                    delta_F=val[0]-origin[0] if calculated else None,delta_R=val[1]-origin[1] if calculated else None,
                    delta_J=rr.get('delta'),direction_prediction=rr.get('predicted',rr.get('direction_prediction')),
                    plan_weight_F=1. if arm=='A' else RULE['F_weight'],initial_radius=rr.get('radius',.17),
                    scale=rr.get('scale'),**ds,
                    actual_peak_mm=actual_peak(name,rr['base'],tag) if calculated else None,
                    min_cover_mm=min(metric['cover_mm']) if metric else None,
                    gel_mm3=metric['gel_mm3'] if metric else None,
                    plus_mm3=metric['core_vol_mm3'][0] if metric else None,
                    minus_mm3=metric['core_vol_mm3'][1] if metric else None,
                    width_mm=q.get('spans_0p145_mm',[None]*3)[2],
                    mass_mg=fr.get('mg'),wall_mm=max(0,-min(hard_y(tag))) if calculated else None,
                    forward_source='009' if reused else ('010' if calculated else 'skipped'),
                    reverse_source='009' if reused else ('010' if gr else 'cached'),
                    recovered_gradient=bool(gr and rr.get('cached')),
                    forward_s=fr.get('forward_s',0.),reverse_s=gr.get('reverse_s',0),
                    assembly_s=rr.get('projection_s'),cached_equivalent=1,steps=fr.get('nsteps',0)))
    return rows

def report():
    rows=rows10()
    csvout('updates.csv',rows)
    selected=read(OUT/'selected.json')
    costs={}
    for name in ('U0','H12p'):
        for arm in ('A','B'):
            r=[u for u in rows if (u['seed'],u['arm'])==(name,arm)]
            assert selected['best'][name+arm]==r[-1]['best_tag']
            costs[name+arm]=dict(slots=len(r),cached_forwards=sum(u['forward_source']=='009' for u in r),
                cached_reverses=sum(u['reverse_source']!='010' for u in r),
                rejected=sum(not u['accepted'] for u in r),
                new_forward_seconds=sum(u['forward_s'] for u in r if u['forward_source']=='010'),
                new_reverse_seconds=sum(u['reverse_s'] for u in r if u['reverse_source']=='010'),
                projection_seconds_recorded=sum(u['assembly_s'] or 0. for u in r))
    actual={p.stem:read(p) for p in (OUT/'runs').glob('*.json')}
    grad={p.stem:read(p) for p in (OUT/'gradients').glob('*.json')}
    rebuilt=[read(p) for p in (OUT/'rebuild').glob('*.json')]
    nominal=read(OLD/'budget.json')
    probes=[k for k in actual if k.startswith(('contact_','cores_'))]
    nominal_g=[read(OLD/'gradients'/(k+'.json'))['reverse_s'] for k in nominal['adjoints']]
    nominal_f=[read(OLD/'runs'/(k+'.json'))['forward_s'] for k in nominal['groups']['baseline']+nominal['groups']['proposal']]
    components=[k for k in grad if k.endswith(('plus','minus'))]
    half=read(OUT/'halftime.json')
    cases=[read(p) for p in sorted((OUT/'fem').glob('*.json')) if not p.stem.endswith('_mesh')]
    ledger=dict(arms=costs,slot_reference_s=float(np.median(nominal_g)+np.median(nominal_f)),
        reference_forward_s=float(np.median(nominal_f)),reference_reverse_s=float(np.median(nominal_g)),
        extensions={u['trial']:read(OUT/'updates'/(u['trial']+'.json'))['cutting_extensions'] for u in rows
            if u['forward_source']=='010' and read(OUT/'updates'/(u['trial']+'.json')).get('cutting_extensions')},
        independent_solid_s=sum(read(p).get('seconds',0) for p in (OUT/'solids').glob('*.json')),
        solver_check=dict(COMSOL=cases,full_count=sum(c['end']>.95 for c in cases)),
        shared=dict(historical_8T=['U0_0','U0_repeat','H12p_0','U0_0_dense','U0_3_dense',*nominal['groups']['directions']],
          old_adjoint=['U0_0'],probes=probes,probe_forward_s=sum(actual[k]['forward_s'] for k in probes),
          segment_adjoints=components,segment_reverse_s=sum(grad[k]['reverse_s'] for k in components),
          half_baseline_s=half['forward_s'],half_baseline_steps=half['nsteps'],rebuilt=rebuilt),
        extra_dense=read(OUT/'dense.json'),
        new_totals=dict(forward_count=len(actual)+1+len(rebuilt),forward_steps=sum(a['nsteps'] for a in actual.values())+80000+sum(r['steps'] for r in rebuilt),
           forward_s=sum(a['forward_s'] for a in actual.values())+half['forward_s']+sum(r['forward_s'] for r in rebuilt),
           reverse_count=len(grad),reverse_s=sum(a['reverse_s'] for a in grad.values()),
           replay_steps=sum(a['replay_steps'] for a in grad.values()),force_reassemblies=sum(a['force_reassemblies'] for a in grad.values()),
           hardware='CPU float64',gpu_bytes=0))
    put(OUT/'budget.json',ledger)
    print('cost',costs,ledger['new_totals'])

if __name__=='__main__':report()
