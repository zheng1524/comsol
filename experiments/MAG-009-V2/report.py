"""Summarize the frozen experiment and account for every reserved integration."""
import numpy as np
from mapping import OUT,S,read,put,CFG,SEEDS,zero,flat,bay
from boundary import refskin,skin,check
from trials import qload
from post import write_csv
from mechanics import STEPS
from tangent import displacement,face_data

def face_changes(name,tag):
    g=SEEDS[name]
    q=qload(OUT/'designs'/(tag+'.json'))
    ref,tri,f=refskin(name,.33)
    p=skin(g,ref,zero(g)['body'])
    pos,n,w=face_data(p,tri)
    c=bay(g,np.zeros(6))[0]
    delta=skin(g,ref,q['body'])-p
    dn=np.einsum('ij,ij->i',n,delta[tri].mean(1))
    for i,face in enumerate(('-Y','+Y','-Z','+Z','-X','+X')):
        mask=f[tri[:,0]]==i
        if i==0:
            mask&=~((abs(pos[:,0]-c[0])<3)&(abs(pos[:,2])<4))
        v=dn[mask]
        yield dict(tag=tag,face=face,rms_normal_mm=np.sqrt(np.average(v*v,weights=w[mask])),
                   min_normal_mm=v.min(),max_normal_mm=v.max())

def main():
    grads={p.stem:read(p) for p in sorted((OUT/'gradients').glob('*.json'))}
    scores={p.stem:read(p) for p in sorted((OUT/'runs').glob('*.json'))}
    solid=read(OUT/'solids.json')['checks']
    branches={'baseline':[], 'directions':[], 'repeat':[], 'proposal':[], 'refinement':[], 'regularization':[]}
    table=[]
    for tag,r in scores.items():
        assert r['status']=='complete'
        kind=('regularization' if tag.endswith('v007') else 'refinement' if tag.endswith('dense')
              else 'repeat' if tag=='U0_repeat' else 'directions' if tag.startswith('fd_')
              else 'baseline' if tag.endswith('_0') else 'proposal')
        branches[kind].append(tag)
        with np.load(OUT/'tracks'/(tag+'.npz')) as f:
            st=f['stats']
            interval=st[4*S['frames_per_cycle']+1:]
            xyz=f['cm']
            rot=f['R']
        table.append(dict(tag=tag,kind=kind,mesh=r['level'],points=r['quadrature'],
            v0_mm_s=CFG['regularization_mm_s'] if kind=='regularization' else 1000*S['regularization_mm_ms'],
            forward_s=r['forward_s'],x4=xyz[160,0],x8=xyz[-1,0],J=r['J'],
            **{'step'+str(i+5):v for i,v in enumerate(r['steps'])},gel_mm3=r['volume_mm3'][0],
            positive_mm3=r['volume_mm3'][1],negative_mm3=r['volume_mm3'][2],
            gel_delta_mm3=r['gel_delta'],mag_delta_mm3=r['mag_delta'],mass_mg=r['mg'],
            delta_mg=r['delta_mg'],det_min=r['det_min'],det_max=r['det_max'],
            wall_overlap_mm=r['occupied_pen_mm'],scored_overlap_mm=max(interval[:,2]),bond_peak_mm=r['bond_mm'],
            support_ratio=r['support_ratio'],min_port_center_mm=r['min_port_center_mm'],
            box_center_range_mm=np.linalg.norm(np.ptp(rot[160:,0],0)),
            angle_range_deg=np.degrees(np.ptp(np.arctan2(rot[160:,4,0],rot[160:,4,1])))))
    write_csv('runs.csv',table)
    rows=[];raw_checks={};faces=[]
    for name,n in [('U0',3),('H12p',1)]:
        peak=lambda a:max(abs(np.concatenate(displacement(name,np.array(a)))))
        for j in range(n+1):
            t=name+'_'+str(j)
            r=scores[t]
            step=read(OUT/'updates'/(t+'.json')) if j else None
            c=step['certificate'] if step else read(OUT/'hard_check.json')[name]
            raw=step['raw'] if step else np.zeros(989)
            if j:
                base=flat(qload(OUT/'designs'/(step['base']+'.json')))
                raw_checks[t]=check(name,base+raw)
                faces.extend(face_changes(name,t))
            a=step['actual'] if step else np.zeros(989)
            p=np.array(read(OUT/'designs'/(t+'.json'))['pose'])
            s=solid[t]
            rows.append(dict(tag=t,base=step['base'] if step else '',decision=(
                ('accepted' if step['accept'] else 'rejected') if j else 'initial'),
                reason=step['reason'] if j else 'start',J=r['J'],prediction=step['predicted'] if j else '',
                observed=step['delta'] if j else '',noise=step['noise'] if j else '',
                active=','.join(x[0] for x in step['active']) if j else '',scale=step['scale'] if j else '',
                raw_peak_linear_mm=peak(raw),actual_peak_linear_mm=peak(a),
                **{k+'_peak_linear_mm':abs(z).max() for k,z in zip(('body','plus','minus','case'),displacement(name,np.array(a)))},
                gel_mm3=c['gel_mm3'],positive_mm3=c['core_vol_mm3'][0],negative_mm3=c['core_vol_mm3'][1],
                gel_check_mm3=s['gel_0p145_mm3'],positive_cover_mm=c['cover_mm'][0],negative_cover_mm=c['cover_mm'][1],
                case_cover_mm=c['cover_mm'][2],core_gap_lb_mm=c['core_distance_lb'],
                bridge_lb_mm=min(c['core_bay_bridge_lb']),thickness_lb_mm=min(c['thickness_lb']),rail_lb_mm=c['rail_lb'],
                **dict(zip(('X_mm','Y_mm','Z_mm'),s['spans_0p145_mm'])),case_translation_mm=np.linalg.norm(p[:3]),
                case_rotation_deg=np.degrees(np.linalg.norm(p[3:])),gel_quad_error_mm3=r['gel_delta'],
                magnet_quad_error_mm3=r['mag_delta'],mass_error_mg=r['delta_mg'],mass_mg=r['mg']))
    write_csv('steps.csv',rows)
    write_csv('face_changes.csv',faces)
    put(OUT/'unprojected.json',raw_checks)
    dirs=read(OUT/'directions.json')
    write_csv('derivatives.csv',[{k:v for k,v in c.items() if k in
        ('group','h','adjoint','fd','tangent_change','error','signal','state')} for c in dirs['checks']])
    budget=dict(completed=len(scores),reserved_limit=S['max_steps'],steps_each=STEPS,groups=branches,
        full_steps=len(scores)*STEPS,forward_seconds_sum=sum(r['forward_s'] for r in scores.values()),
        adjoints=list(grads),reverse_seconds_incl_replay=sum(g['reverse_s'] for g in grads.values()),
        replay_steps=sum(g['replay_steps'] for g in grads.values()),
        force_reassemblies=sum(g['force_reassemblies'] for g in grads.values()),
        phase_wall_s={k:read(OUT/(k+'.json'))['wall_s'] for k in ('directions','chosen','refinement','regularization')},
        short_checks=read(OUT/'precheck.json'),short_gradient=read(OUT/'short_derivative.json'),
        compute='CPU float64, GPU not used',allocated_gpu_bytes=0)
    put(OUT/'budget.json',budget)
    print('integrations',len(scores),'forward s',budget['forward_seconds_sum'],'adjoint s',budget['reverse_seconds_incl_replay'])
    print('replays',budget['replay_steps'],'force reassemblies',budget['force_reassemblies'])
if __name__=='__main__':main()
