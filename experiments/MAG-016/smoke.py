"""Isolated static unit test of shape plumbing with random dual weights. No trajectory or COMSOL."""
import common as c
import shutil, tempfile
if __name__=='__main__':
    path=c.LOC/'unit'
    path.mkdir(exist_ok=True)
    real=c.OUT
    c.OUT=path/'study';c.LOC=path/'local'
    for p in [c.OUT,c.LOC]:p.mkdir(exist_ok=True)
    shutil.copyfile(real/'lattice.npz',c.OUT/'lattice.npz')
    import figures as f
    f.FIG=path
    f.build('S00')
    rng=c.np.random.default_rng(16001)
    z=rng.standard_normal((12288,9))
    charts=f.gradients(z)
    f.save_gradient(charts)
    pairs=[]
    for name,ix in [('shell',[0]),('cores',[1,2]),('joint',[0,1,2])]:
        pair=f.group(charts,ix,name,z,z*0)
        print(name,pair['delta_pred'],pair['delta_table'],pair['attempts'])
        assert pair['delta_pred']>0
        if name!='joint':pairs.append(pair)
    c.put(path/'test.json',dict(pairs=pairs))
    f.surfaces_chart(c.read(path/'test.json'))
    print('Unit test in ignored path only',path)
