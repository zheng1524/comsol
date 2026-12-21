"""Local additive attribution of the ACTUAL first steps at both starts."""
from lab import *
from propose import groups,grads
from compare import csvout
from search10 import RULE,prior
from scipy.optimize import nnls

def finite_shift(tag):
    """Post hoc diagnostic only. Can a scaled, cyclically shifted baseline explain this trajectory?"""
    base=profile(xcm('U0_0'))
    response=profile(xcm(tag))
    # Nonnegative weights on successive cyclic rolls are exactly a nonnegative
    # amplitude and a linear interpolation at every possible fractional shift.
    fits=[]
    for k in range(-20,20):
        X=np.column_stack([np.roll(base,k),np.roll(base,k+1)])
        coeff,error=nnls(X,response)
        fits.append((error,k,coeff))
    error,k,w=min(fits,key=lambda r:r[0])
    return dict(amplitude=sum(w),shift_bins=k+w[1]/sum(w),
                residual_over_change=error/np.linalg.norm(response-base))

def basis(name):
    if name=='U0':return grads()
    # Only two projections were computed at H. This inversion is for
    # attribution, never a second independent gradient closure test.
    comp=np.array(read(OUT/'gradients'/'H12p_0_B.json')['g'])
    return np.linalg.solve(np.array([[1.,1.],[RULE['F_weight'],1.]]),np.vstack((grad9('H12p_0'),comp)))

def attribution(name,arm):
    r=read(prior(name,arm,1));tag=r['tag']
    x=np.array(r['actual'])
    g=basis(name)
    forecast=g@x
    actual=sections(xcm(tag)-xcm(r['base']))
    data={}
    for label,ix in groups(name).items():
        d=g[:,ix]@x[ix]
        data[label]=dict(F=d[0],R=d[1],sum=d.sum(),F_rate=d[0]/.375,R_rate=d[1]/.625)
    np.testing.assert_allclose([sum(b[k] for b in data.values()) for k in ('F','R')],forecast)
    return dict(tag=tag,group=data,predicted=forecast,measured=actual,residual=actual-forecast)

def main():
    summary={};records=[]
    for name in ['U0','H12p']:
        for arm in ['A','B']:
            if not prior(name,arm,1).exists():continue
            r=attribution(name,arm)
            summary[name+arm]=r
            print(name+arm,'forecast',r['predicted'],'measured',r['measured'])
            for key,v in r['group'].items():
                records.append(dict(start=name,arm=arm,tag=r['tag'],part=key,**v))
                if key in ('cores','contact'):print(key,round(v['F'],6),round(v['R'],6))
    put(OUT/'attribution.json',summary)
    csvout('attribution.csv',records)
    put(OUT/'finite_shift.json',{g+'_'+s:finite_shift(g+'_'+s)
        for g in ('cores','contact') for s in ('pos','neg')})
if __name__=='__main__':main()
