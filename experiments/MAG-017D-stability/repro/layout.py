"""Derive the actual initial body, device and core locations from each frozen input."""
from screen_batch import LOCAL, ROSTER, check_inputs, locked, read
from verify_points import basis
import numpy as np
import csv
def geometry():
    plan=locked(LOCAL);inputs=check_inputs(LOCAL)
    N,_,h=basis();result=[];twins=[]
    for c,s in ROSTER.items():
        d=LOCAL/'prepared'/c
        m=read(d/'mapping.json')
        with np.load(d/'input.npz',allow_pickle=False) as z:g=dict(z)
        assert bool(g['static_ok']) and m['angles_deg']==s['angles']
        if c in ('B0','C0'):twins.append(g)
        pts=np.einsum('eia,qi->eqa',g['x'][g['e']],N).reshape(-1,3)
        dv=g['gauss'].reshape(-1,10)[:,:5]*h.prod()/8
        v=dv.sum(0)
        np.testing.assert_allclose(v,m['phases'],atol=.001,rtol=0)
        np.testing.assert_allclose(v[1:3],s['cores'],atol=.001,rtol=0)
        pos=dv.T@pts/v[:,None]
        com=(g['mass']@g['x'])/g['mass'].sum()
        np.testing.assert_allclose(com,m['cm'],atol=1e-8,rtol=0)
        lid=int(pos[1,0]>pos[2,0])+1
        assert s['low_x']==lid
        low,high=s['angles'][lid-1],s['angles'][2-lid]
        if c in ('C0','D0','N0','G0','R0'):assert [low,high]==ROSTER['C0']['angles']
        row=dict(code=c,run_id=s['run_id'],mass_g=m['mg']/1000,initial_gap_mm=m['initial_gap'],
                 prior_table_equal=inputs[c]['matches_prior_table'],low_core=lid,low_deg=low,high_deg=high,
                 spacing_x_mm=abs(pos[1,0]-pos[2,0]),spacing_3d_mm=np.linalg.norm(pos[1]-pos[2]),
                 vertices=len(g['x']),elements=len(g['e']),static_ok=bool(g['static_ok']))
        for name,xyz in zip(('cm','body','core1','core2','battery','pcb'),[com,*pos]):
            row.update({name+'_'+ax+'_mm':val for ax,val in zip('xyz',xyz)})
        row.update(V1_mm3=v[1],V2_mm3=v[2],mag1_A_m=g['M'][0].tolist(),mag2_A_m=g['M'][1].tolist())
        result.append(row)
        print(c,'low',lid,'X|Z for cores, battery, PCB',np.round(pos[1:,[0,2]],3).tolist(),'mass %.5fg'%row['mass_g'])
    assert set(twins[0])==set(twins[1])
    differences=[k for k in twins[0] if not np.array_equal(twins[0][k],twins[1][k])]
    assert differences==['M'] and inputs['B0']['table']==inputs['C0']['table']
    with (LOCAL/'layout.csv').open('w',encoding='utf-8-sig',newline='') as stream:
        w=csv.DictWriter(stream,fieldnames=list(result[0]));w.writeheader();w.writerows(result)
    print(len(twins[0])-1,'identical B05 arrays; differing fields:',differences)
if __name__=='__main__':geometry()
