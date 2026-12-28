from common import *
T=read(ROOT/'protocol.json')['trust']
def allocate(c,delta):
    c=np.asarray(c,dtype=float)
    assert c.shape==(5,) and np.isfinite(c).all() and np.all(c>=0) and 0<delta<=T['ceiling']
    return c*(delta/np.linalg.norm(c)) if np.any(c) else np.zeros(5)
def radius(P,A,eps,r,delta,feasible,critical):
    assert P>eps and r<=delta and np.isfinite([P,A,eps,r,delta]).all()
    rho=A/P
    if A < -eps:reason='reversal'
    elif not feasible:reason='infeasible'
    elif A<=eps:reason='unresolved'
    elif rho<T['low']:reason='low_ratio'
    else:reason='accepted'
    ok=reason=='accepted'
    if reason=='reversal':nxt=None
    elif not ok or rho<T['shrink_below']:nxt=delta*T['shrink']
    elif rho>T['grow_above'] and r>=T['edge']*delta and not critical:nxt=min(T['ceiling'],T['grow']*delta)
    else:nxt=delta
    return dict(reason=reason,accepted=ok,rho=rho,next_delta=nxt)
