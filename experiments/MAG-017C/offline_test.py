"""Isolated software integration check. No COMSOL calls, no inference from the synthetic gradients."""
from update import *
import tempfile,importlib
def isolated(tree):
    # The new paths are installed only in this short-lived test interpreter.
    data=tree/'study';loc=tree/'local'
    for k in ['design','imports','lattice','patches']:shutil.copytree(OUT/k,data/k)
    for k in ['seeds.json','offline.json','protocol.json']:
        if (OUT/k).exists():shutil.copyfile(OUT/k,data/k)
    loc.mkdir()
    shutil.copyfile(LOC/'B1_mesh.npz',loc/'B1_mesh.npz')
    old_out,old_loc=OUT,LOC
    for mod in list(sys.modules.values()):
        if not getattr(mod,'__file__',None) or Path(mod.__file__).parent!=ROOT:continue
        for k,v in list(vars(mod).items()):
            if isinstance(v,Path):
                if v.is_relative_to(old_out):setattr(mod,k,data/v.relative_to(old_out))
                elif v.is_relative_to(old_loc):setattr(mod,k,loc/v.relative_to(old_loc))
    assert TRIAL.is_relative_to(data) and AUD.is_relative_to(data) and LOC==loc
    base=load(ROOT.parent/'MAG-017B/study/evidence/B1v.npz')
    # Uniform translation would destroy contact and orientation tests. Load recorded nodal displacements on the original host only.
    old=ROOT.parents[2]/'mag-017b/experiments/MAG-017B/local/B1v/native.npz'
    if not old.exists():raise FileNotFoundError('Optional archived reference not on this machine')
    sample=load(old)
    np.testing.assert_array_equal(sample['data'],base['data'])
    rng=np.random.default_rng(1703)
    outputs=[]
    for label,mode,end,n in [('MOCK8','adjoint',.96,321),('MOCK2','adjoint',.24,81)]:
        d=read(OUT/'design/B1.json')
        r=dict(label=label,name='B1',model='mock',state='solved',source='test',settings='test',mode=mode,dt=.001,key=d['key'],mesh=filehash(lattice('B1')),end=end,code='mock',
               trace=dict(uniform=True,consecutive=True,last=[n*3-3,n*3-3],backward_last=[n*6-6,0]))
        pack(LOC/label/'native.npz',data=sample['data'][:n],nm=sample['nm'][:n])
        s=analyze(r)
        assert s['ok']
        a=load(OUT/'evidence'/(label+'.npz'))
        np.testing.assert_allclose(a['cm'],base['cm'][:n],atol=1.e-11)
        if n==321:assert abs(s['S6']-read(OUT/'offline.json')['S6'])<1.e-11
        table0=rng.standard_normal((len(mesh('B1')['tb']),9))*.3
        angles=np.array([-8.,4.]) if n==321 else np.zeros(2)
        pack(LOC/'adjoint'/(label+'.npz'),table=table0,direct=table0/20,angle=angles,probe=angles)
        r['measure']=dict(contact_norm=1,history_norm=1,adjoint_sha=sha(table0),terminal_mm=base['cm'][n-1,0])
        put(TRIAL/(label+'.json'),r)
        if n==321:
            put(TRIAL/'MOCKF.json',dict(r,label='MOCKF',mode='forward'))
            put(AUD/'MOCKF.json',dict(s,label='MOCKF'))
            shutil.copyfile(OUT/'evidence/MOCK8.npz',OUT/'evidence/MOCKF.npz')
        outputs.append(s['ok'])
    proposal=propose(rec('MOCK2'),rec('MOCK8'),['MOCK8','MOCKF'])
    assert proposal['r']<=1 and len(proposal['allocation'])==5
    assert proposal['validate']
    res=shape_only(proposal)
    assert res=='B2s'
    print('Mock integration passed',outputs)
if __name__=='__main__':
    with tempfile.TemporaryDirectory(dir=LOC) as t:isolated(Path(t))
