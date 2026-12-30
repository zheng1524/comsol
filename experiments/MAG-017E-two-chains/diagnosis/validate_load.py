"""Independent reference field in SI, and magnetic virtual work using each nodal coordinate."""
from experiment import *
D=Path(os.environ['MAG017D_ROOT'])
sys.path.insert(0,str(D))
import sphere
import common as c
def check():
    err=[];work=[]
    q,x0,r,meta=get_grid('C0')
    cells,grad,lever,hg,N,W,pr=q[:7]
    dr=drive('S150P')[1]
    for step in (0,12500,12596,15000,33773,49999):
        unit=sphere.drive(step*K.DT/1000)
        for x in [np.array([49.,10.,0.]),np.array([83.,5.,-2.]),np.array([12.,8.,7.])]:
            B,G=sphere.field(x*.001,unit)
            b,j=K.field_check(x,dr[step])
            err.append([max(abs(b-B)),np.max(abs(j*1000-G)),np.max(abs(j-j.T)),abs(np.trace(j))])
        for u in [int(np.argmax(pr[:,2])),int(np.argmin(pr[:,2]))]:
            X=x0[cells[u]]+np.array([2.,10.,.1])
            X=X@np.array([[1,.03,.01],[.07,1,.01],[0.,0.,1.]])
            V=np.zeros_like(X);ids=np.arange(8,dtype=cells.dtype)[None,:]
            def elastic(d):
                f=np.zeros_like(X);n=np.zeros(8)
                K.elastic(X,V,ids,grad,lever,hg,N,W[u:u+1],pr[u:u+1],d,f,n)
                assert max(n)==0.
                return f
            force=elastic(dr[step])-elastic(np.zeros(4))
            m=np.r_[pr[u,2:4],0.]
            def potential(v):
                B,_=sphere.field(np.mean(v,axis=0)*.001,unit)
                return -B@(v.T@grad@m)
            fd=np.empty_like(X)
            for i in range(8):
                for j in range(3):
                    inc=np.zeros_like(X);inc[i,j]=.00001
                    fd[i,j]=(potential(X-inc)-potential(X+inc))/(2*.00001)
            work.append(np.max(abs(force-fd))/np.max(abs(force)))
    assert np.max(err)<1.e-11 and max(work)<3e-7
    # Kinematic controls, ensuring a changed start phase never reverses rotation.
    for code in ('U120R','U150P','S120R','S150P','S150Y','S150X','M150P','E150P','L150P'):
        p,d,g=drive(code)
        assert abs(g[2500]-K.G0)<1.e-14 and np.all(g[2500:]==K.G0)
        t=np.arange(p*4,p*5)
        b=d[t,:2]
        if code[0]=='S':b=b*[1.,2.]
        assert np.all(b[:-1,0]*b[1:,1]>b[1:,0]*b[:-1,1])
    data=dict(physics=key,frame_count=len(err),nodes_checked=len(work)*24,magnetic_work_max_relative=max(work),
      B_error_T=max(v[0] for v in err),G_error_T_m=max(v[1] for v in err),sphere_source=sha(D/'sphere.py'),
      timing_source=sha(D/'timing.py'),nominal_code='S150P',dt_ms=K.DT,solver_units='mg mm ms')
    print(data);c.put(BASE/'load_check.json',data)
if __name__=='__main__':check()
