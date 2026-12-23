"""Register an independently feasible first-step design, without crediting invalid-baseline gain."""
from runs import *
from shape import patch_mask

def register():
    p=OUT/'restart.json'
    if p.exists():return read(p)
    valid=[]
    for path in (OUT/'decisions').glob('*_diag.json'):
        r=read(path)
        if r['valid'] and read(OUT/'plans'/path.name)['certificate']['feasible']:valid.append(r['tag'])
    assert valid==['K3_033_diag']
    tag=valid[0]
    d=design(tag);c=np.array(d['spec']['bay'])
    ref=design('K3_033')
    assert d['angles']==ref['angles'] and d['spec']==ref['spec'] and len(d['steps'])==1
    certificate=inspect(fields_of(d),c,True)
    assert certificate['feasible'] and result(tag)['valid']
    a=dict(tag=tag,certificate=certificate,baseline=result(tag)['J'],used_slots=1,remaining=2,
           rule='All individually admissible first trials. No gain credited against a failed reference.',
           patch=patch_mask(tag,c),time=now())
    put(p,a)
    return a
if __name__=='__main__':
    a=register();log('new feasible baseline',a['tag'],a['baseline'])
    if 'reverse' in sys.argv:reverse(a['tag'])
