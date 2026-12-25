"""Only reads MAG-012, never runs its solver."""
from common import *
import csv
OLD=Path(os.environ.get('MAG013_OLD',ROOT.parent/'MAG-012'/'study'))
NAMES=['D','tilt','lateral','weak']

def outputs(cm,R,ratio):
    a=cm[160:];z=a[:,2]-a[0,2]
    angle=np.arctan2(R[160:,:,5,1],R[160:,:,4,1])
    assert len(a)==161 and len(ratio)==160
    return np.array([(a[-1,0]-a[0,0])/4,np.mean(angle**2),np.mean(z**2),np.mean(np.maximum(0,.1-ratio)**2)])

def repeated(t):
    x=np.concatenate([t['x0']+.001*t['u'],t['R'][:,:,:2] if t['cm'].shape[-1]==2 else t['R'][:,:,0]],axis=1)
    d=x[160:]-t['cm'][160:,None,:];w=np.r_[t['mass'],t['mb']]
    return [np.sqrt((np.square(d[k:]-d[:-k]).sum(2)@w)/w.sum()).max() for k in (40,80)]

