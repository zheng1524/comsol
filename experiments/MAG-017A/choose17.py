"""Keep the two angle tests paired. Numerical and physical failures have no admissible score."""
from audit17 import *
from collections import defaultdict
CN={'advance':'未连续向前','steady':'后段衰减','upright':'姿态翻转','roll':'侧倾超限','side':'横漂超限','slide':'持续侧滑','support':'平均承载超限','flight':'连续无载','determinant':'行列式保护'}
TAGS={'common':'共同','paired':'配对','native':'原向'}
def why(r):return '、'.join(CN.get(x,x) for x in r['failed']) or '合格'
def passed(r):return r is not None and r['status']=='pass'
def choose():
    plan=rows();data={r['run_id']:read(OUT/'results'/(r['run_id']+'.json')) for r in plan}
    audits={r['run_id']:r for r in csv.DictReader((OUT/'bindings.csv').open(encoding='utf8'))}
    grouped=defaultdict(list)
    for r in data.values():grouped[r['id']].append(r)
    best={name:max([r for r in group if passed(r)],key=lambda q:q['D'],default=None) for name,group in grouped.items()}
    rank={g:sorted([r for r in best.values() if passed(r) and r['group']==g],key=lambda x:-x['D']) for g in ['B','N','history']}
    selected=rank['B'][:2]+rank['N'][:2]
    seen=set()
    for r in rank['history']:
        if r['family'] not in seen and len(seen)<2:
            selected.append(r);seen.add(r['family'])
    assert len(selected)==6 and len(seen)==2
    chosen=[r['run_id'] for r in selected]
    reserves=[r['run_id'] for g in rank.values() for r in g if r['run_id'] not in chosen and r['id']!='S00']
    controls=['S00_native','R2_corrected_native','N17002_paired','N17002_common','B04_common']
    for n in selected:
        controls.extend(r['run_id'] for r in grouped[n['id']] if r['run_id'] not in chosen)
    spec=dict(recommended=chosen,reserves=reserves,controls=list(dict.fromkeys(controls)),
            diagnostic_only=[r['run_id'] for r in data.values() if not passed(r)]+[x['run_id'] for x in expanded()],
            gate='Wait for user-confirmed identifiers before formal COMSOL. No active remagnetization.')
    for f in [HERE/'study'/'selection.json',OUT/'selection.json']:put(f,spec)
    short=[];decisions=[];pairs=[];aggregate=[]
    for i,r in enumerate(selected,1):
        a=audits[r['run_id']]
        short.append(dict(seat=i,**{k:r[k] for k in ['id','run_id','group','family','mode','D','cycles','roll_deg','peak_Z_mm','net_Z_mm','sustained','support','weak_samples','air_samples','longest_air_ms']},
            **{k:a[k] for k in ['core1_deg','core2_deg','goal1','goal2','X1','Z1','X2','Z2','min_gap_mm','battery_pcb_mm','input_id']}))
    for name,group in grouped.items():
        r=best[name];first=group[0]
        if not r:reason='无合格磁向'
        elif r['run_id'] in chosen:reason='本组入选' if first['group']!='history' else '本家族合格最高'
        elif first['group']=='history':reason='同家族仅一席，低于本族最优'
        else:reason='本组合格排名在两席之后'
        row=dict(id=name,group=first['group'],family=first['family'],pair=first['pair'],decision=reason,
                 best_valid=r['D'] if r else None,best_mode=r['mode'] if r else '',run_id=r['run_id'] if r else '')
        for opt in group:
            k=opt['mode']
            row[k+'_D']=opt.get('D');row[k+'_verdict']=why(opt)
            row[k+'_role']=('推荐' if opt['run_id'] in chosen else ('位次较低' if opt==r else '同构型较低') if passed(opt) else '不计入合格排名')
        decisions.append(row)
    for mode in ['common','paired','best']:
        sample={}
        for g in ('B','N'):
            valid=[]
            for name,group in grouped.items():
                if group[0]['group']!=g:continue
                case=best[name] if mode=='best' else next(r for r in group if r['mode']==mode)
                sample[g,int(group[0]['pair'])]=case
                if passed(case):valid.append(case['D'])
            aggregate.append(dict(mode=mode,group=g,eligible=len(valid),layouts=6,mean_valid=np.mean(valid) if valid else None,
                median_valid=np.median(valid) if valid else None,top_valid=max(valid) if valid else None))
        for i in range(1,7):
            a,b=sample['B',i],sample['N',i]
            row=dict(mode=mode,pair=i)
            for g,r in zip(('B','N'),(a,b)):
                ref=next(x for x in plan if x['group']==g and int(x['pair'])==i)
                row.update({g:ref['id'],g+'_mode':r['mode'] if r else '',g+'_D':r.get('D') if r else None,
                    g+'_status':why(r) if r else '无合格磁向',g+'_valid':passed(r)})
            row.update(B_minus_N_valid=a['D']-b['D'] if passed(a) and passed(b) else None,
                       B_minus_N_observed=a['D']-b['D'] if a and b and 'D' in a and 'D' in b else None)
            pairs.append(row)
    for k,tab in [('shortlist',short),('decisions',decisions),('pairs',pairs),('summary',aggregate)]:
        emit(k,tab)
    print('Shortlist',chosen)
if __name__=='__main__':choose()
