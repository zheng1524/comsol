"""Read and validate the actual accepted fields. No genotype reconstruction on restart."""
from design import *
import subprocess
NEXT=ROOT/'next_start'
def export(tag):
    p=NEXT/tag
    if (p/'manifest.json').exists():
        restored(tag);return
    r=result(tag);d=read(path(tag))
    assert r['ok']
    if d['parent']:assert read(OUT/'tests'/(tag+'.json'))['eligible']
    z,f=fields(tag)
    pack(p/'material.npz',a=np.array(f,dtype='<f8'))
    put(p/'physics.json',S)
    # Only fixed hardware and angles are required once the material fields are stored.
    meta=dict(id=tag,parent=d['parent'],hashes=hashes(f),configuration=digest(S),physics=__import__('account').physics,
         rigid=dict(Q=z['Q'],angles=z['angles']),contact=dict(ground='ABS',mu=.52,pattern='implicit exterior including repaired bottom',window=S['window_mm']),
         lattice=dict(origin=LO,pitch=H,shape=SH),geometry=d['geometry'],baseline=r['outputs'],verified_eligible=True,
         hash_algorithm='SHA256 contiguous little-endian f64 C order per field',order=['envelope','core1','core2'])
    meta['settings_hash']=digest([meta['rigid'],meta['contact'],meta['lattice']])
    put(p/'manifest.json',meta)

def restored(tag):
    p=NEXT/tag
    m=read(p/'manifest.json')
    assert m['id']==tag and digest(read(p/'physics.json'))==m['configuration']==digest(S)
    assert m['physics']==__import__('account').physics
    assert m['settings_hash']==digest([m['rigid'],m['contact'],m['lattice']])
    f=list(load(p/'material.npz')['a'])
    assert hashes(f)==m['hashes'] and list(f[0].shape)==m['lattice']['shape']
    z=m['rigid'];geo=inspect(f,z['Q'])
    assert geo['ok'] and abs(geo['gel']-m['geometry']['gel'])<1e-6
    return z,f
def initialize(tag):
    z,f=restored(tag)
    return Grid(z,S['mu']['ABS'],f)
def verify_export(tag):
    export(tag)
    subprocess.run([sys.executable,str(ROOT/'restart.py'),'--check',tag],check=True,cwd=ROOT)
    record=read(NEXT/tag/'proof.json')
    assert record['pid']!=os.getpid() and record['hashes']==read(path(tag))['hashes']
    log('readback',tag,record['pid'],record['hashes'][0][:12])
if __name__=='__main__':
    assert sys.argv[1] in ('--check','--inspect')
    tag=sys.argv[2];m=initialize(tag)
    q=read(NEXT/tag/'manifest.json')
    np.testing.assert_allclose(m.c,q['rigid']['Q'])
    record=dict(id=tag,hashes=hashes(m.fields),settings_hash=q['settings_hash'],grid=m.info(),pid=os.getpid(),time=now(),
                init='material.npz without decoder')
    if sys.argv[1]=='--check':put(NEXT/tag/'proof.json',record)
    print(tag,'3 field hashes and fixed settings OK',m.info()['mg'],'mg')
