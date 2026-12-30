"""Offline sensitivity comparison. Never dispatch from these bounds or use them as measurements."""
from propose_e import *
from model_e import *
def estimate(ch):
    l=get_line(ch)
    root=l['root']; v=metrics(root)
    model=get_model(l,root);assert model['indices']==list(range(5))
    params=param_at(l,root)
    records=[]
    for rad in (1.,1.5,2.):
        z,res=direction(v,l,model,rad)
        if z is None:
            records.append(dict(radius=rad,solver=res))
            continue
        q=repaired(root,params,z,rad)
        y=assess_prediction(v,l,model,q)
        records.append(dict(radius=rad,linear_upper_S6=6*np.linalg.norm(model['G'][0])*rad,
               signed_direction=z,physical_radius=q['r'],static_adjustment=q['log'],forecast=y))
        print(ch,'R',rad,q['r'],'ideal bound',records[-1]['linear_upper_S6'],'after map',y['predicted_delta_D']*6,
              'max missing fraction',y['unrepresented_table_fraction'],'protected',y['protected'])
    dump(S/'offline'/(ch+'_range.json'),dict(at=now(),meaning='ex-ante local model diagnostic, no measurement or launch',
        root=root,observations=l['probes'],S6_base=v['S6_mm'],g6=model['G'][0]*6,remaining=records),True)
if __name__=='__main__':
    for ch in 'PS':
        if not (S/'offline'/(ch+'_range.json')).exists():estimate(ch)
