from run import *
from adjoint import backward
def gradfile(tag,name):return LOC/(tag+'_'+name+'_grad.npz')
def reverse(tag,names=NAMES):
    row=result(tag)
    assert row['ok'],row['issues']
    m,y,key=base(tag)
    assert key==row['key']
    ratio=trajectory(tag)['ratio']
    def single(name):
        label=tag+'_'+name;sig=digest([key,name,fingerprint('adjoint measure')])
        dest=gradfile(tag,name);tmp=LOC/(label+'_part.npz')
        meta=OUT/'adjoint'/(label+'.json')
        if dest.exists():
            with np.load(dest) as g:assert str(g['key'])==sig
            assert read(meta)['key']==sig
            return
        saved=None;n=0
        if tmp.exists():
            saved=load(tmp);n=int(saved['steps'])
            assert str(saved['key'])==sig
        def pulse(j,err,data):
            log(label,j//40,'T remaining',err)
            if j>0:pack(tmp,False,j=j,key=sig,error=err,steps=STEPS-j*STRIDE,**{'a%d'%i:a for i,a in enumerate(data)})
        with charge(label,'R',STEPS-n,prefix_steps=n,key=sig):
            grad,info=backward(m,y,name,ratio,pulse,saved)
            assert all(np.isfinite(a).all() for a in grad)
            put(meta,dict(key=sig,outputs=row['outputs'],norms=[np.linalg.norm(a) for a in grad],hashes=hashes(grad),**info))
            pack(dest,False,key=sig,a=grad)
        tmp.unlink(missing_ok=True)
    pool2(single,names)
def grads(tag,names=NAMES):
    a={}
    for k in names:
        p=load(gradfile(tag,k))
        assert hashes(p['a'])==read(OUT/'adjoint'/(tag+'_'+k+'.json'))['hashes']
        a[k]=p['a']
    return a
if __name__=='__main__':
    with exclusive():
        pool2(observe,BASE)
        reverse(BASE[0],['D','lateral','tilt','weak'])
