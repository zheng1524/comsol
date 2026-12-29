"""Validate every imported input, marker, and generated solver deck WITHOUT running it."""
from prepare import ROOT, ROSTER, file_sha
from build import geometry, build, spec
from motion_screen import _markers
from timing import rig_id
from pathlib import Path
import tempfile, json, numpy as np
def test(base):
    records=json.loads((base/'inputs.json').read_text())
    assert records['fixture_id']==rig_id() and list(records['cases'])==list(ROSTER)
    twins=[]
    with tempfile.TemporaryDirectory() as tmp:
        for code,seed in ROSTER.items():
            p=base/code
            files=[p/'input.npz',p/'mapping.json']
            rec=records['cases'][code]
            assert [file_sha(v) for v in files]==[rec['mesh'],rec['record']]
            g,r=geometry(*files)
            assert r['id']==code and r['key']==rec['key']==seed['key'] and r['angles_deg']==seed['angles']
            assert bool(g['static_ok'])
            for name in ('pcb','battery','shell'):
                markers=g[name+'_markers_mm']
                xyz=_markers(g,markers,np.zeros((1,len(g['x']),3)))(0,1)
                np.testing.assert_allclose(xyz[0],markers+[0.,1.2,0.],rtol=0,atol=1e-10)
            if code in ('B0','C0'):twins.append(g)
            for solver in ('auto','hnlin'):
                w=Path(tmp)/(code+solver)
                m=build(w,spec(),*files,newton=solver)
                assert m['canonical'] and m['sha_table']==rec['table'] and m['fixture_id']==rig_id()
                s=(w/'Robot17.java').read_text()
                for val in ('"dtech","'+solver+'"','"maxiter",48','"tstepsbdf","manual"','range(0,0.001,','"timestepbdf",dt','"bdforder","2"','"rtol",1e-6','"atolglobal","1e-9"','.runAll();'):
                    assert s.count(val)==1,val
                assert ('"initstep",1.' in s)==(solver=='auto')
            print('PASS',code,'markers, geometry, auto/hnlin source, inputs',flush=True)
    for k in twins[0]:
        if k!='M':np.testing.assert_array_equal(twins[0][k],twins[1][k],err_msg='B05 control mismatch '+k)
    assert not np.allclose(twins[0]['M'],twins[1]['M'])
    print('PASS all paired data identical except M. No COMSOL call.')
if __name__=='__main__':test(ROOT/'local'/'prepared')
