"""One source of score and contrast tables. Missing values stay blank."""
from native import *
import csv,io
from geometry import reference
from search import KS,zero,design
def csvfile(name,rows,fields=None,folder=OUT):
    buff=io.StringIO(newline='')
    w=csv.DictWriter(buff,fieldnames=fields or list(dict.fromkeys(k for r in rows for k in r)),lineterminator='\n')
    w.writeheader()
    for row in rows:
        w.writerow({k:dump(v) if isinstance(v,(dict,list,np.ndarray)) else v for k,v in row.items()})
    put(folder/name,'\ufeff'+buff.getvalue())
def contrast_keys():
    pairs=[]
    for k in KS:
        B=f'B{k}-P';r,p,o,a,i=[f'{g}-K{k}' for g in 'RPOAI']
        pairs.extend([(r,B),(p,r),(o,p),(i,o),(o,B)])
        if k>1:pairs.extend([(o,a),(a,p)])
    for name in 'RPO':
        for i,j in [(2,1),(3,2)]+([(3,1)] if name=='O' else []):
            pairs.append((f'{name}-K{i}',f'{name}-K{j}'))
    return pairs
def contrast(tab):
    result=[]
    for l,r in contrast_keys():
        def diff(suffix):
            a=tab.get(l+suffix,{}).get('S')
            b=tab.get(r+suffix,{}).get('S')
            return a-b if a is not None and b is not None else None
        d,t,h=map(diff,['','-half','-fine'])
        bound=None
        if l.startswith('I') or r.startswith('B'):status='仅名义' if d is not None else '缺失'
        elif d is not None and tab[l]['input_sha']==tab[r]['input_sha']:status='相同'
        elif None in (d,t,h):status='证据缺失'
        else:
            bound=max(abs(d-t),abs(d-h))
            status='本轮数值复核可分辨' if d*t>0 and d*h>0 and abs(d)>bound else '无法区分'
        result.append(dict(left=l,right=r,d0=d,dt=t,dh=h,body_lengths=None if d is None else d/24,envelope=bound,status=status))
    for k in KS:
        sub=result[[x['left'] for x in result].index(f'R-K{k}'):]
        vals=[x['d0'] for x in sub[:5]]
        if None not in vals:assert abs(sum(vals[:3])-vals[4])<1e-10
    csvfile('contrasts.csv',result)
    csvfile('resolution.csv',[x for x in result if not (x['left'].startswith('I') or x['right'].startswith('B'))])
    return result
def core_rows(key,d):
    ref=reference(d)
    for i in range(d['k']):
        yield dict(slot_id=key,core=i+1,domain=4+i,X=d['x'][i],Y=d['y'][i],Z=0,
                   volume=d['V'][i],share=d['V'][i]/96,length=d['L'][i],base_thickness=2/d['a'],
                   center_thickness=2*(1+.2*d['z'][4])/d['a'],stop_mm=d['L'][i]/2,
                   tick=d['n'][i],angle_deg=d['n'][i]*15,mx=ref['moment'][i][0],my=ref['moment'][i][1],
                   cm=ref['cm'],mag_cm=ref['mag_cm'],inertia=ref['inertia_mg_mm2'],net=ref['net'],
                   net_deg=ref['net_deg'],ratio=ref['ratio'],z=d['z'],gaps=d['gaps'])
def evidence(tab):
    rows=entries()
    csvfile('cost.csv',[dict(slot_id=r['slot_id'],attempt_id=r['attempt_id'],forward=r['forward'],state=r['state'],
        start=r['start'],end=r.get('end'),job_s=r.get('seconds'),cpu_s=r.get('cpu'),reserve_s=r['reserve'],
        compile_s=r.get('compile',{}).get('elapsed'),run_s=r.get('run',{}).get('elapsed'),
        native_dir='local/'+r['attempt_id'],models=r.get('models'),sha=r.get('receipt_sha')) for r in rows])
    actual=sum(x['forward'] for x in rows)
    elapsed=(datetime.datetime.fromisoformat(rows[-1].get('end',stamp()))-datetime.datetime.fromisoformat(rows[0]['start'])).total_seconds()
    costs=dict(attempts=actual,cumulative_s=spent(),first_to_last_s=elapsed,cpu_s=sum(x.get('cpu') or 0 for x in rows),
               technical=sum(bool(r.get('recovery')) for r in rows),alias=sum('alias' in r for r in tab.values()))
    put(OUT/'cost.json',costs)
    scores=[];cores=[]
    for key,row in tab.items():
        scores.append({k:row.get(k) for k in ['slot_id','state','message','alias','S','body_lengths','P','R','cycles','stable','S_raw',
            'frames','drift','support','horizontal_range','penetration','min_other_edge','crossing','flight_frames','stretch','Jmin',
            'Jdev_q50_q95_q99_max','module_strain','work','impulse_error','cm_error_mm','readback','internal_steps','small_steps',
            'min_step','max_step','nx','ny','minJac','dof','dof_output','geom_sha','input_sha','trace','trace_sha','diag']})
        if not row['spec']['strip']:cores.extend(core_rows(key,row['spec']['design']))
        if row.get('trace') and 'alias' not in row:compress(row)
    csvfile('scores.csv',scores);csvfile('cores.csv',cores)
    friction=[]
    for k in KS:
        group=[tab.get(f'O-K{k}'+s,{}) for s in ('-low','','-high')]
        vals=[r['S'] for r in group if r.get('S') is not None]
        friction.append(dict(k=k,low=group[0].get('S'),nominal=group[1].get('S'),high=group[2].get('S'),
          min3=min(vals) if len(vals)==3 else None,reversal=min(vals)<0<max(vals) if len(vals)==3 else None,
          stable=sum(bool(r.get('stable')) for r in group),valid=len(vals),planned=3))
    csvfile('friction.csv',friction)
    return costs,friction
def compress(row):
    folder=OUT/'compressed';folder.mkdir(exist_ok=True)
    file=folder/row['trace']
    raw=OUT/'traces'/row['trace']
    if not raw.exists():return
    with np.load(raw) as src:
        cols=dict(t=src['t'],cm=src['cm'],resultants=src['integrals'][:,:8],steps=src['steps'])
        if not row['spec']['strip']:
            cols.update(contact=src['integrals'][:,-7:])
            if not row['slot_id'].startswith('T') and not row['slot_id'].endswith(('-low','-high','-half','-fine')):
                cols.update(nodes=src['nodes'],id=src['id'],ids9=src['ids9'],uv4=src['field'][420:480:15,:,:2])
                with np.load(OUT/'traces'/row['diag']) as di:
                    cols.update(arch=di['arch'],peak_x=di['peak_x'],kappa=np.max(abs(di['curvature']),axis=1),touch=di['contact'])
        np.savez_compressed(file,**cols)
def training(tab):
    rounds=[read(f) for f in sorted((OUT/'rounds').glob('*.json'))]
    records=[]
    for h in rounds:
        for k in KS:
            keys=[f'T{h["index"]}-{h["label"]}-K{k}{s}' for s in 'pm']
            records.append(dict(round=h['index'],active=h['label'],k=k,radius=h['c'],valid=h['valid'],
                  plus=h['scores'].get(f'K{k}p'),minus=h['scores'].get(f'K{k}m'),epsilon=h['epsilon'],
                  before=h['before'][k-1],after=h['after'][k-1],inputs=[tab.get(s,{}).get('spec') for s in keys],
                  hashes=[h['inputs'].get(s) for s in keys],reject=h['rejected'],**h['details'][k-1]))
    csvfile('updates.csv',records,None if records else ['round','active','k','reason'])
    if not (OUT/'tooling.json').exists():return
    exploration=[]
    for k in KS:
        start=design(zero(k));end=read(OUT/'tooling.json')['plans'][k-1]['after']
        probes=[r['spec']['design'] for s,r in tab.items() if s.startswith('T') and r['spec']['design']['k']==k]
        for name in ('x','y','V','n'):
            for i in range(k):
                def val(d):return d[name][i]*(15 if name=='n' else 1)
                def dist(d,e):
                    delta=abs(val(d)-val(e))
                    return min(delta,360-delta) if name=='n' else delta
                span=max([dist(p,start) for p in probes]+[0])
                changes=sum(dist(design(h['before'][k-1]),design(h['after'][k-1]))>1e-9 for h in rounds)
                exploration.append(dict(k=k,core=i+1,parameter=name if name!='n' else 'angle_deg',start=val(start),
                    max_probe=span,changed_rounds=changes,final=val(end),
                    result='有变化' if dist(start,end)>1e-8 else '已探索但回到起点' if span>1e-8 else '从未生效'))
    csvfile('exploration.csv',exploration)
