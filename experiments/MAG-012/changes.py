from shape import *
from scipy.spatial.transform import Rotation
from scipy.optimize import least_squares
def dot(g,d):return float(np.einsum('ijk,ijk->',g,d))
def centroid(f):
    # Anti-aliased volume moments on the geometry lattice.
    q=np.clip(.5+f.ravel()/(H*1.3),0,1)
    return q@XYZ/q.sum()
def residual(f,new):
    a,b=centroid(f),centroid(new)
    ratio=(volume(new)/volume(f))**(1/3)
    p=edge(f)
    x=(p-a)*ratio
    g=norm(new)
    def fun(u):
        y=x@Rotation.from_rotvec(u[:3]).as_matrix().T+b+u[3:]
        iw=simplex(np.ascontiguousarray(y))
        return interp(new,iw=iw)/interp(g,iw=iw)
    opt=least_squares(fun,np.zeros(6),max_nfev=20)
    return dict(centroid_before=a,centroid_after=b,centroid_move=b-a,scale=ratio,
                rotation=opt.x[:3],translation_fit=opt.x[3:],rms_after_fit=np.sqrt(np.mean(opt.fun**2)))

