"""One shared half-dt baseline and its two independent adjoints. Never a search oracle."""
if __name__=='__main__':
    import os,sys,time
    from pathlib import Path
    base=Path(__file__).resolve().parent
    sys.path.insert(0,str(base.parent/'MAG-009-V2'))
    os.environ['NUMBA_CACHE_DIR']=str(base/'local'/'numba_half')
    for k in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):os.environ[k]='1'
    from mapping import S
    S['dt_ms']=.012
    from lab import *
    from concurrent.futures import ThreadPoolExecutor
    assert STEPS==80000 and STRIDE==250
    t=time.perf_counter()
    tag='U0_0_dt2'
    m=Grid('U0').design(params('U0_0'))
    path2=LOC/(tag+'.npz')
    if path2.exists():
        with np.load(path2) as f:d=dict(f)
    else:
        log('half timestep baseline')
        a=time.perf_counter()
        d=run_forward(m)
        b=time.perf_counter()
        np.savez(path2,**d)
        put(OUT/'halftime.json',dict(cm=d['cm'],contribution=sections(d['cm'][:,0]),dt=DT,nsteps=STEPS,forward_s=b-a))
    with ThreadPoolExecutor(2) as pool:
        r=pool.submit(reverse,m,d,tag,'plus',1-mask())
        v=reverse(m,d,tag,'minus',mask())
        u=r.result()
    log('half timestep done',sections(d['cm'][:,0]),time.perf_counter()-t)
