"""Common time base, acceptance and behaviour. Only performance and support enter search."""
from common import *
from mechanics import G0

def summarize(m,y,span,checks=None):
    x,r,p,cm,st=[y[k] for k in ('x','R','pressure','cm','stats')]
    is3=x.shape[-1]==3
    out=dict(steps=y['steps'],frames=len(x),numeric=False,usable=False,legacy=False,D=None)
    if not y['ok']:return dict(out,issues=['det_guard'],failure=y['steps'])
    cm0=cm[160:]
    dist=np.diff(cm0[::40,0]);score=(cm0[-1,0]-cm0[0,0])/4
    pts=np.concatenate([x,r[:,:,0] if is3 else r[:,:,:2]],1)
    w=np.r_[m.mass,m.mb]/m.total
    np.testing.assert_allclose(np.einsum('n,tni->ti',w,pts),cm,atol=1e-9)
    d=pts[160:]-cm0[:,None,:]
    rep=np.sqrt(((d[40:]-d[:-40])**2).sum(2)@w).max()
    ww=p[160:-1];s=ww.sum(1);active=s>.01*m.total*G0
    move=spread=None
    if active.any():
        u=d[:-1,:len(m.mass),0][active];q=ww[active]/s[active,None]
        cop=(u*q).sum(1)
        move=np.ptp(np.percentile(cop,[5,95]))/span
        spread=np.mean(np.sqrt((q*(u-cop[:,None])**2).sum(1)))/span
    ratio=s.mean()/(m.total*G0)
    air=st[160:,8 if is3 else 5].max()
    up=r[:,:,4,1] if is3 else np.cos(r[:,:,2])
    flip=bool(up.min()<=0)
    bond=st[:,3:5].max(0)
    tests=dict(det=bool(st[:,0].min()>.5 and st[:,1].max()<1.6),penetration=bool(st[:,2].max()<.25),
               bonds=bool(bond.max()<1),upright=not flip,support=bool(.8<ratio<1.2),
               finite=bool(np.isfinite(pts).all() and np.isfinite(p).all()))
    if checks:tests.update(checks)
    issues=[k for k,v in tests.items() if not v]
    numeric=not issues
    if air>2.5:issues.append('flight')
    if rep>.45 or np.ptp(dist)>max(.08,.35*abs(score)):issues.append('transient')
    if min(dist)<=0:issues.append('back')
    out.update(D=score,cycles=dist,repeat=rep,movement=move,spread=spread,air_ms=air,ratio=ratio,
               penetration=st[:,2].max(),flipped=flip,slips=bond,det=[st[:,0].min(),st[:,1].max()],
               numeric=numeric,usable=not issues,issues=issues,legacy=bool(not issues and score>=.30),
               checks=tests,drift=cm0[-1]-cm0[0],loaded=active.sum())
    return out

def save_track(path,m,y,**extra):
    # Lossless CM, rigid poses and support. Positions relative to rest in micrometres.
    disp=np.rint(1000*(y['x']-m.x0))
    pack(path,cm=y['cm'],R=y['R'],mass=m.mass,mb=m.mb,x0=m.x0,n=m.n,ids=m.ids,
         u=disp.astype('i2' if abs(disp).max()<32760 else 'i4'),pressure=y['pressure'].astype('f'),
         stats=y['stats'],**extra)
def trajectory(tag):
    q=load(OUT/'tracks'/(tag+'.npz'))
    q['x']=q['x0']+q['u']*.001
    return q
