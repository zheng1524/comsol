"""Pure scalar contact check. No trajectory steps."""
from common import *
from mechanics import normal_impulse

def main():
    assert not EXPLICIT
    maxerr=0.;maxres=0.;exp=[];imp=[]
    for a in [.0001,.003,.03,.12,.2,.5,1.]:
        for v in np.linspace(-1.,.6,81):
            j=normal_impulse(v,a)
            q=v+j
            D=1-.65*q/np.hypot(.03,q)
            k=.65*.03**2*a/(.03**2+q*q)**1.5
            maxres=max(maxres,abs(j-a*D))
            h=1.e-6
            measured=[(normal_impulse(v+h,a)-normal_impulse(v-h,a))/(2*h),
                      (normal_impulse(v,a+h)-normal_impulse(v,a-h))/(2*h)]
            analytic=np.array([-k,D])/(1+k)
            maxerr=max(maxerr,max(abs(measured-analytic)))
            exp.append(1-.65*.03**2*a/(.03**2+v*v)**1.5)
            imp.append(1+analytic[0])
    r=dict(samples=len(exp),max_residual=maxres,max_vjp_error=maxerr,
           explicit_slope_range=[min(exp),max(exp)],implicit_slope_range=[min(imp),max(imp)])
    assert maxerr<1.e-6 and maxres<1.e-10
    put(OUT/'contact_test.json',r)
    print(r)
if __name__=='__main__':main()
