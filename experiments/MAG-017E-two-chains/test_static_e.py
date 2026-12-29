"""Temporary E integration test, no solver and no trial taken. Use the recovered B0."""
from paths_e import *
import tempfile, shutil
import design_e, endpoint_e, basis_e
from basis_e import m
import geometry as geom
from build import build
from timing import spec
def check():
    check_core()
    source='B0'
    name='B_P_999'
    params=basis_e.charts(source,'advance')
    perturb=basis_e.repaired(source,params,np.array([.45,-.25,.51,.28,-.39]),1.)
    print('Offline input check only',source)
    with tempfile.TemporaryDirectory(dir=L) as tmp:
        root=Path(tmp);work=root/'maker'
        for lib in (design_e,endpoint_e):
            lib.L=root
            lib.WORK=work
            lib.S=root/'study'
            lib.JOBS=root/'jobs'
        for lib in (m,geom):
            lib.OUT=work/'study';lib.LOC=work/'local'
        for fn in ('seeds.json','design/B0.json','lattice/B.npz','imports/B0.json'):
            q=work/'study'/fn
            q.parent.mkdir(parents=True,exist_ok=True)
            shutil.copyfile(WORK/'study'/fn,q)
        rec=design_e.register(name,source,perturb,'probe','P',{})
        w=root/'jobs'/name
        build(w,spec(),root/'inputs'/(name+'.npz'),root/'study/imports'/(name+'.json'),newton='hnlin')
        meta,seed=endpoint_e.validate_input(w)
        assert rec['key']==meta['key']==seed['key']
        print('PASS',rec['actual_radius'],'mm3',rec['volume_mm3'],'angle changes',rec['angle_change_deg'])
        for k in ['design','patches','imports','plans']:assert not (S/k/(name+('.npz' if k=='patches' else '.json'))).exists()
    print('No launch. No research inputs saved.')
if __name__=='__main__':check()
