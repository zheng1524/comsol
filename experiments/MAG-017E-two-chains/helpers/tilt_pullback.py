"""PCB roll on the 017D grid. Gradients are wrt actual marker positions in mm
at fixed reference markers, NOT wrt robot design, and do not include dynamics.
The motion_screen.py verdict, not this smooth surrogate, determines eligibility.
"""
import numpy as np

def _skew(v):
    x,y,z=v.T
    o=np.zeros_like(x)
    return np.stack((o,-z,y,z,o,-x,-y,x,o),axis=1).reshape(-1,3,3)

def tilt(reference_mm, positions_mm, beta=100., derivative=True):
    """reference (n,3) and absolute positions (1201,n,3) including preload.
    Use motion_screen._markers(g,p,u)(0,1201), where u has units mm.
    Returns raw signed roll, inclusive exceedance intervals, soft excess, and
    optionally d_soft_d_positions_per_mm. Never unwrap across a singularity.
    """
    p=np.asarray(reference_mm,float)
    a=np.asarray(positions_mm,float)
    if p.ndim!=2 or p.shape[1]!=3 or a.shape!=(1201,*p.shape):
        raise ValueError('expected 1201 frames of PCB markers')
    if not (np.isfinite(p).all() and np.isfinite(a).all() and np.isfinite(beta) and beta>0):
        raise ValueError('nonfinite input or invalid beta')
    x=p-p.mean(0)
    if np.linalg.matrix_rank(x)<2:raise ValueError('degenerate reference')
    f=(a-a.mean(1,keepdims=True)).transpose(0,2,1) @ x
    u,_,vt=np.linalg.svd(f)
    u[:,:,2]*=np.linalg.det(u@vt)[:,None]
    r=u@vt
    v=r[:,:,1]
    denom=v[:,1]**2+v[:,2]**2
    if np.min(denom)<1.e-10:raise ValueError('undefined PCB roll projection')
    rad=np.unwrap(np.arctan2(v[:,2],v[:,1]))
    deg=np.degrees(rad)
    limit=np.deg2rad(12.)
    z=np.concatenate((rad/limit-1,-rad/limit-1))
    m=z.max()
    e=np.exp(beta*(z-m));weights=e/e.sum()
    # Include the first and last frames; intervals are not merged across a gap.
    bounds=np.flatnonzero(np.diff(np.r_[False,abs(deg)>12.,False])).reshape(-1,2)
    out=dict(roll_deg=deg,peak_roll_deg=float(abs(deg).max()),peak_ms=int(abs(deg).argmax()),
             upright=bool(v[:,1].min()>0),
             intervals_ms=[(int(i),int(j-1)) for i,j in bounds],
             soft_excess=float(m+np.log(e.sum())/beta),raw_excess=float(m))
    if not derivative:return out
    if abs(rad[0])>np.pi-.001 or np.any(abs(np.diff(rad))>=np.pi-.001):
        raise ValueError('unsafe unwrap branch')
    # R^T F=S is symmetric. Differentiate skew(R^T F)=0 in body coordinates.
    # K omega = vex(B-B^T), K=tr(S)I-S, B=R^T dF. Adjoint of this 3x3 system:
    rt=r.transpose(0,2,1);s=rt@f
    k=np.trace(s,axis1=1,axis2=2)[:,None,None]*np.eye(3)-s
    if np.max(np.linalg.cond(k))>1.e9 or np.linalg.eigvalsh(k).min()<=0:
        raise ValueError('singular rotation derivative')
    dv=np.column_stack((np.zeros(len(v)),-v[:,2],v[:,1]))/denom[:,None]
    body=np.cross([0.,1.,0.],(rt@dv[...,None])[...,0])
    adj=np.linalg.solve(k.transpose(0,2,1),body[...,None])[...,0]
    dtheta=(weights[:1201]-weights[1201:])/limit
    df=(r@_skew(adj))*dtheta[:,None,None]
    out['d_soft_d_positions_per_mm']=x@df.transpose(0,2,1)
    return out
