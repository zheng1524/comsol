"""Future gradients: derivatives w.r.t. sampled normal reaction / weight, NOT design derivatives.
A future adjoint must propagate these through the actual dynamics, including preload.
"""
import numpy as np
from timing import START,NFRAMES,SAMPLE_MS
from stability import P
def ks(v,beta):
    m=np.max(v)
    e=np.exp(beta*(v-m));s=e.sum()
    return float(m+np.log(s)/beta),e/s
def seeds(r,beta=100.):
    """Return upper smooth maxima of the two normalized violations and both dr gradients."""
    r=np.asarray(r,float)
    if SAMPLE_MS!=1 or r.shape!=(NFRAMES,) or not np.isfinite(r).all() or beta<=0 or not np.isfinite(beta):
        raise ValueError('full trajectory and positive smoothing required')
    j=np.arange(START,NFRAMES)
    a,w=ks(r[j]/P['peak_bw']-1,beta)
    grad=np.zeros((2,NFRAMES));grad[0,j]=w/P['peak_bw']
    end=np.repeat(j,P['window_ms'])
    begin=end-np.tile(np.arange(1,P['window_ms']+1),len(j))
    b,v=ks((r[end]-r[begin])/P['rise_bw']-1,beta)
    np.add.at(grad[1],end,v/P['rise_bw'])
    np.add.at(grad[1],begin,-v/P['rise_bw'])
    return np.array([a,b]),grad
if __name__=='__main__':
    rng=np.random.default_rng(172)
    for r in [np.ones(NFRAMES),rng.random(NFRAMES)*4]:
        r[START-1]=.1;r[START]=4.6;r[-1]=4.6
        v,W=seeds(r)
        for k in range(8):
            d=rng.normal(size=NFRAMES);h=1e-6
            approx=(seeds(r+h*d)[0]-seeds(r-h*d)[0])/(2*h)
            np.testing.assert_allclose(W@d,approx,atol=2e-7)
        np.testing.assert_allclose(W.sum(1),[1/P['peak_bw'],0],atol=1e-12)
        assert W[1,START-1]<0 and W[0,-1]>0
    print('PASS sampled-load derivatives only: ties, preload boundary, last frame and 16 directional checks.')
