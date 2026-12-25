from reverse import *
from shutil import copyfile
def start():
    assert (C/'score.json').exists() and (C/'sealed.json').exists()
    m=model(A);d=read(path(A))
    k=digest([physics,d['z'],d['hashes']])
    assert physics==read(OLD/'next_start'/A/'manifest.json')['physics']
    old=Path(os.environ.get('MAG013_CACHE',ROOT.parents[2]/'mag-013-gradient-guided'/'experiments'/'MAG-013'/'local'))/(A+'.npz')
    cache=LOC/(A+'.npz');used=False
    if old.exists() and not cache.exists():
        y=load(old);t=load(OLD/'study/tracks'/(A+'.npz'))
        assert str(y['key'])==k==read(OLD/'study/runs'/(A+'.json'))['key']
        np.testing.assert_array_equal(y['R'],t['R'])
        np.testing.assert_allclose(y['cm'],t['cm'],atol=1e-11)
        np.testing.assert_array_equal(np.rint((y['x']-m.x0)*1000),t['u'])
        assert np.all(y['v'][0]==0) and len(y['x'])==321 and y['v'].dtype==np.float64
        copyfile(old,cache);used=True
        assert filehash(cache)==filehash(old)
    r=observe(A)
    np.testing.assert_allclose(r['outputs'],read(OLD/'study/runs'/(A+'.json'))['outputs'],rtol=1e-10)
    if not (OUT/'restart.json').exists():
        put(OUT/'restart.json',dict(time=now(),id=A,reused=used,cache=filehash(cache),key=k,physics=physics,output=r['outputs'],cost_F=int(not used)))
    log('restart verified',read(OUT/'restart.json'))
    reverse(A,['D','lateral','weak','tilt'])
if __name__=='__main__':
    with exclusive():start()
