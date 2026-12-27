"""Synthetic cotangent plumbing tests, isolated in local/. Never run a physical solve here."""
from update import *
import tempfile
def check(tag):
    import update,geometry,common,mapping,shape,pullback,judge,gauss,native as runner
    old=OUT;name=tag+'0'
    with tempfile.TemporaryDirectory(prefix='dry-',dir=LOC) as path:
        tmp=Path(path)
        for folder in ['lattice','design','imports']:
            shutil.copytree(old/folder,tmp/folder)
        shutil.copy(old/'seeds.json',tmp/'seeds.json')
        for module in [update,geometry,common,mapping,shape,pullback,judge,gauss,runner]:
            module.OUT=tmp;module.LOC=tmp/'local'
        update.PROPOSALS=tmp/'draft';update.DECISIONS=tmp/'outcomes';update.HIST=tmp/'h'
        g=mesh(name)
        q=np.random.default_rng(17).standard_normal((len(g['tb']),9))*.001
        u=dict(rad_gradient=[.2,-.1],repeat_D_error=1e-7)
        update.combine=lambda *args:(q,np.zeros_like(q),np.array(u['rad_gradient']),dict(u))
        update.audit=lambda lab:dict(cycles=[1]*4,drift=[0]*4,slip=[0]*4,early_mm=1,late_mm=1,roll_deg=0,
           peak_side=0,mean_support=1,balanced_support=1,unloaded=0,minimum_shell_y=0,ok=True,values=[1])
        base=dict(name=name,label=name+'a8')
        p=propose(tag,base,base)
        assert np.allclose(p['delta_deg'],[2,-1])
        child=p['name']
        assert restore(child)[2]['key']==p['key']
        assert shape_only(p)==child+'s'
        assert route(tag)==(name,1.,[])
        assert p==propose(tag,base,base)
        print(tag,'static test only',[(a['added_mm3'],a['lost_mm3'],a['peak']) for a in p['parts']])
if __name__=='__main__':
    if len(sys.argv)>1:check(sys.argv[1])
    else:
        for tag in 'BNR':subprocess.run([sys.executable,'-B','dry_test.py',tag],check=True)
