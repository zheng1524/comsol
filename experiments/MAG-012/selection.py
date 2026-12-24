"""Freeze before the first mutation. Do not use phase or wave information here."""
from screen import *
def freeze():
    file=OUT/'selection.json'
    if file.exists():return read(file)
    rows=[get(q['id']) for q in first_plan()['rows']]
    valid=[q for q in rows if q['numeric']]
    measured=[q for q in rows if q.get('runs',{}).get('H',{}).get('numeric')]
    dims=2 if len(measured)<8 else 3 if len(measured)<24 else 4
    def feats(q):
        h=q['runs']['H'];return np.array([h['movement'],h['spread']])
    splits=np.quantile([feats(q) for q in measured],np.arange(1,dims)/dims,axis=0)
    # Only H measurements with valid numerical checks can calibrate H behaviour.
    # Never use invalid L as an elite. When no elite exists, use the MAG-005 fallback
    # only for a single diagnostic batch, and explicitly mark every failed parent.
    pool=[q for q in rows if q['J'] is not None]
    first=max(pool,key=lambda q:(q['eligible'],q['numeric'],q['runs']['H']['usable'],q['J']))
    def clean(q):
        return all(all(v['checks'][i] for i in ('det','upright','bonds','support')) for v in q['runs'].values())
    options=[q for q in pool if q['root']!=first['root'] and clean(q)]
    second=max(options,key=lambda u:(u['eligible'],u['numeric'],np.linalg.norm(feats(u)-feats(first)),u['geometry']['count']!=first['geometry']['count']))
    assert not valid and len(measured)==1
    secs=sum(q['seconds'] for q in rows)
    reasons=['唯一高摩擦单地通过件，记录低摩擦的失效，双地均有效者为零。',
        '另一个根，在两地均完整、行列式、姿态、承载和黏结过关的其余件中，高摩擦支撑二指标欧氏距离最大。保留穿透和后退。']
    obj=dict(created=now(),model=model,initial=[q['id'] for q in rows],geometry=sum(q['geometry']['ok'] for q in rows),
         numeric=[q['id'] for q in valid],H_calibration=[q['id'] for q in measured],dimensions=dims,splits=splits,
         calibration_note='只用首批高摩擦数值有效的单地支撑量，中位数只能作退化分界，不推断格间覆盖。',
         pool=[dict(id=q['id'],J=q['J'],support=feats(q),clean=clean(q),state=q['state']) for q in pool],
         chosen=[first['id'],second['id']],reasons=reasons,batches=1,initial_seconds_sum=secs,
         stop='双地均有效的初代数为零。按空档回退做一批等额扰动、结构操作和新生，用于失效分析，不继续繁衍。')
    put(file,obj)
    return read(file)
if __name__=='__main__':
    with exclusive():log(freeze()['chosen'])
