"""An extra matched pair at the inherited transition speed. Run in a fresh process."""
if __name__=='__main__':
    from concurrent.futures import ThreadPoolExecutor
    import os,sys,math,time
    from mapping import CACHE,OUT,CFG,S,Grid,read,put
    speed=CFG['regularization_mm_s']/1000
    # Numba caches module constants. Keep this one-off numerical control in
    # a distinct cache and check the compiled law before calling the solver.
    assert 'numba' not in sys.modules and 'mechanics' not in sys.modules
    os.environ['NUMBA_CACHE_DIR']=str(CACHE/f'control_{speed}')
    S['regularization_mm_ms']=speed
    from trials import trial,qload
    from mechanics import friction,MU
    j,k=friction(.001,0.,0.,.001)
    assert abs(k-(1-MU*j/math.sqrt(.001**2+speed**2+(MU*j)**2)))<1.e-12
    start=time.perf_counter()
    pick=read(OUT/'chosen.json')
    tags=['U0_0',pick['comparison']]
    path=OUT/'regularization.json'
    if not path.exists():
        n=sum(not (OUT/'runs'/(t+'_v007.json')).exists() for t in tags)
        assert len(list((OUT/'runs').glob('*.json')))+n<=S['max_steps']
        def integrate(t):
            return trial(Grid('U0'),t+'_v007',qload(OUT/'designs'/(t+'.json')))
        with ThreadPoolExecutor(max_workers=2) as pool:
            a,b=pool.map(integrate,tags)
        put(path,dict(first=a['tag'],last=b['tag'],delta=b['J']-a['J'],speed_mm_ms=speed,
                      probe_factor=k,wall_s=time.perf_counter()-start))
