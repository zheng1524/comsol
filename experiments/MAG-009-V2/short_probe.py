"""A reproducible mixed-variable derivative check in the settling phase."""
import time,numpy as np
from mapping import Grid,zero,parts,OUT,put
from mechanics import run_forward
from adjoint import backward

if __name__=='__main__':
    t=time.perf_counter()
    m=Grid("U0")
    m.design(zero(m.g))
    n=2250
    d=run_forward(m,n)
    a,st=backward(m,d,{18:1.})
    dr=np.random.default_rng(70).normal(size=989)
    dr[-3:]*=.1
    h=.00001
    v=[run_forward(m.design(parts(s*h*dr)),n)['cm'][-1,0] for s in (1,-1)]
    ag=a@dr
    fd=(v[0]-v[1])/(2*h)
    assert abs(ag-fd)<1.e-7
    put(OUT/'short_derivative.json',dict(steps=n,repeats=3,h=h,adjoint=ag,centered=fd,
        seconds=time.perf_counter()-t,**st))
    print(ag,fd)
