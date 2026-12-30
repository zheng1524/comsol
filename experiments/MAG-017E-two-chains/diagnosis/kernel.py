"""Extend the archived explicit dynamics, leaving strain, friction, damping and inertia unchanged.
The cell magnetic potential in mg mm^2 / ms^2 is -(F m).B(xc).
The magnetic translation term at each node is G.T @ (F m) / 8. Rigid battery acts at its centre.
"""
from prepare import BASE,E,L,A,sha,js
import sys,shutil
SOURCE='dfb6f9bf00857caef514d4cbc3718472c455fa7e312977dd7d8f873a7ee8a14d'
FIELD="""
@njit(cache=True,inline="always")
def spherical(x,drive,b,jac):
    # drive[:2] is proportional to the local direction of B for a uniformly rotating field.
    # The matched rotor gives (-cos(phi),sin(phi),0) for phi=pi/2 + omega*t.
    ux=-drive[0];uy=drive[1]
    r0=x[0]-50.;r1=x[1]+95.;r2=x[2]
    rr=r0*r0+r1*r1+r2*r2
    assert rr>25.**2
    dn=1./math.sqrt(rr)
    k=(1.22*25.**3/3.)*dn**3
    s=(r0*ux+r1*uy)*dn
    for i in range(3):
        a=(r0 if i==0 else (r1 if i==1 else r2))*dn
        m=(ux if i==0 else (uy if i==1 else 0.))
        b[i]=k*(3.*a*s-m)
        for h in range(3):
            t=(r0 if h==0 else (r1 if h==1 else r2))*dn
            u=(ux if h==0 else (uy if h==1 else 0.))
            jac[i,h]=3.*k*dn*(a*u+t*m+s*((1. if h==i else 0.)-5.*a*t))
@njit(cache=True,nogil=True)
def field_check(x,d):
    b=np.empty(3);jac=np.empty((3,3))
    spherical(x,d,b,jac)
    return b,jac

"""
CELL="""
        if drive[3]>0.5:
            spherical(xc,drive,field,jac)
            for a1 in range(3):
                wforce=0.
                for a2 in range(3):
                    wforce+=jac[a2,a1]*(F[a2,0]*mag+F[a2,1]*pr[e,3])
                for h1 in range(8):f[idx[h1],a1]+=.125*wforce
"""
BATT="""
        if d==0 and drive[3]>0.5:
            axis=R[d,3:,1]
            for a1 in range(3):
                for a2 in range(3):
                    force[a1]-=ALPHA*axis[a2]*jac[a2,a1]*(axis[0]*field[0]+axis[1]*field[1]+axis[2]*field[2])
"""
# The response is sampled at the current position before advancing. Include all
# microstep extrema as well as support at the original 3-ms sampling instants.
LOOP="""
@njit(cache=True,nogil=True)
def solve(x,R,A,dr,g,initial,dtstride):
    ct=len(dr)-1
    stats=np.zeros(9);stats[0]=1.;stats[1]=1.
    v=np.zeros_like(x);v1=np.empty_like(x);x1=np.empty_like(x);R1=np.empty_like(R)
    f=np.empty_like(x);n=np.empty(len(f))
    mass=A[7];mb=A[10];m=mass.sum()+mb.sum()
    data=np.zeros((ct//dtstride+1,10))
    audit=np.zeros(7)
    audit[0]=1.e22
    for j in range(ct+1):
        if j%dtstride==0:
            i=j//dtstride
            for a in range(3):
                q=0.
                for k in range(len(x)):q+=mass[k]*x[k,a]
                data[i,a]=(q+mb[0]*R[0,0,a]+mb[1]*R[1,0,a])/m
            data[i,3]=math.atan2(R[0,5,1],R[0,4,1])
            data[i,4]=math.atan2(R[1,5,1],R[1,4,1])
            data[i,5]=R[1,4,1]
            data[i,6]=R[0,4,1]
        if j==ct:break
        stats[5]=0.
        if not forward_step(x,v,R,x1,v1,R1,dr[j],g[j],A,f,n,stats):return j,data,stats,audit
        support=stats[5]/(DT*m*G0)
        if j%dtstride==0:
            i=j//dtstride
            data[i,7]=support
            for a in range(3):
                for k in range(len(x)):data[i,8]+=mass[k]*v[k,a]*(1. if a==0 else 0.)
            data[i,8]=(data[i,8]+mb[0]*R[0,1,0]+mb[1]*R[1,1,0])/m
            data[i,9]=stats[6]
        if j>=initial:
            if support<audit[0]:audit[0]=support
            if support>audit[1]:audit[1]=support;audit[2]=j
            audit[3]+=support
            for a in range(2):
                audit[4]=max(audit[4],abs(math.atan2(R[a,5,1],R[a,4,1])))
            if support<1.e-8:audit[5]+=1.
            audit[6]+=max(0.,.1-support)**2
        x,x1=x1,x;v,v1=v1,v;R,R1=R1,R
    return ct,data,stats,audit
"""
def derived():
    src=A/'mechanics.py'
    raw=src.read_text(encoding='utf8')
    import hashlib
    assert sha(src)==SOURCE or hashlib.sha256(raw.replace('\n','\r\n').encode()).hexdigest()==SOURCE
    raw=raw[:raw.index('@njit(cache=True,nogil=True)\ndef roll(')]
    def sub(before,after):
        nonlocal raw
        assert raw.count(before)==1,before
        raw=raw.replace(before,after)
    sub('@njit(cache=True)\ndef elastic',FIELD+'@njit(cache=True)\ndef elastic')
    sub('pr,field,f,n):','pr,drive,f,n):\n    jac=np.empty((3,3));field=drive[:3].copy()')
    sub('        a=G*(RATIO',CELL+'        a=G*(RATIO')
    sub('R1,field,gravity,A,f,n,stats):','R1,drive,gravity,A,f,n,stats):')
    sub('N,w,pr,field,f,n)','N,w,pr,drive,f,n)')
    sub('    if lo<.15:return False','    if lo<.15:return False\n    field=drive[:3].copy();jac=np.empty((3,3))\n    if drive[3]>.5:spherical(R[0,0],drive,field,jac)')
    sub('        R1[d,1]=',BATT+'        R1[d,1]=')
    return raw+LOOP
def compile_kernel():
    out=L/'solver';out.mkdir(exist_ok=True,parents=True)
    for f in ('common.py','config.json'):
        if not (out/f).exists():shutil.copyfile(A/f,out/f)
        assert sha(out/f)==sha(A/f)
    p=out/'response.py'
    s=derived()
    if not p.exists() or p.read_text(encoding='utf8')!=s:p.write_text(s,encoding='utf8',newline='\n')
    sys.path.insert(0,str(out))
    import response as r
    return r
