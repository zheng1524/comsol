"""Calibration against a closed-form mass derivative and a tensor marker. No finite differences."""
from native import *
from gauss import *
def lineset(label):
    lines=raw(label)
    g=mesh('S00')
    ids,co=ids_xyz(g)
    a=load(LOC/label/'native.npz');t=a['data']
    cm,dx=direct(g,a['nm'][-1])
    z=unpack(g,lines)
    k=np.arange(len(z))
    ref=dx.copy()
    if label=='d07':ref[ids,8]+=1.e-3*h.prod()/8*np.sin(1.234*(ids+1))
    pack(OUT/'diagnostics'/(label+'.npz'),unpacked=z,reference=ref,body=t)
    val=dict(cm=cm,absolute_max=abs(z-ref).max(axis=0),relative=np.linalg.norm(z-ref)/np.linalg.norm(ref),norm=np.linalg.norm(z))
    if label=='d05':
        val['scalar_native']=float(read(TRIAL/'d06.json')['export'][-1].split(',')[-1].strip(' ]'))
        delta=g['tb'][:,0]*(k//192/64-.5)
        val.update(expected=delta@dx[:,0],scalar_field=delta@z[:,0])
    if read(TRIAL/(label+'.json'))['mode'].endswith('cross'):
        delta=g['tb'][:,:9]*np.sin(1.234*(k+1))[:,None]
        val=dict(cm=cm,scalar_native=float(next(l for l in lines if l.startswith('M16 SCALAR')).split(',')[-1].strip(' ]')),
                 scalar_field=(z*delta).sum(),direct=(ref*delta).sum(),contact=(delta[:,5:]*z[:,5:]).sum(),
                 contact_norm=np.linalg.norm(z[:,5:]),history_norm=np.linalg.norm(z-dx),peak_support=max(t[:,7]/t[:,1])/9.81)
    put(OUT/'diagnostics'/(label+'.json'),val)
    print(label,val)
    return val
if __name__=='__main__':
    for label in sys.argv[1:]:lineset(label)
