"""Front desk for exactly the two frozen lineages. No automatic retries of failed dynamics."""
from evolve import *
from adjoint import backward
from solidrun import *

def result3(tag,ground,tilt=0):
    return read(OUT/'solid'/(label(tag,ground,tilt)+'.json'))
def approved(tag):
    return all(result3(tag,g)['numeric'] for g in S['mu'])
def reverse(tag,ground):
    name=label(tag,ground)
    dest=LOC/('grad_'+name+'.npz');note=OUT/'adjoint'/(name+'.json')
    rec=result3(tag,ground)
    d=get(tag)['z']
    key=digest([physics,d,ground,0])
    assert rec['key']==key and approved(tag)
    if note.exists():
        assert read(note)['key']==key and dest.exists()
        return list(load(dest)['data'])
    y=load(LOC/(name+'.npz'));assert str(y['key'])==key
    m=Grid(d,S['mu'][ground])
    def progress(k):log(name,'reverse',k//40,'T left')
    with charge(name,'R',STEPS,key=key):
        grad,info=backward(m,y,{320:.25,160:-.25},progress)
        assert all(np.isfinite(a).all() for a in grad)
        pack(dest,False,data=grad)
        pack(note.with_suffix('.npz'),sample=np.array(grad)[:,::2,::2,::2].astype('f'))
        put(note,dict(key=key,ground=ground,norms=[np.linalg.norm(a) for a in grad],**info))
    return grad

def worst(tag):
    return min(S['mu'],key=lambda g:result3(tag,g)['D'])
def prepare():
    for i in freeze()['chosen']:dual(i)
    qualified=[i for i in freeze()['chosen'] if approved(i)]
    put(OUT/'qualified.json',dict(accepted=qualified,declined=[i for i in freeze()['chosen'] if i not in qualified]))
    with ThreadPoolExecutor(2) as pool:
        def probes():
            search(True)
            log('update decisions',follow())
        task=pool.submit(probes)
        for i in qualified:reverse(i,worst(i))
        task.result()
if __name__=='__main__':
    with exclusive():prepare()
