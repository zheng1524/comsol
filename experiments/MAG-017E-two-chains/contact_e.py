"""Reconstruct model contact velocities at the actual integration points.
Nodal displacements are rounded. Check against independent exported forces point in time by point in time.
"""
from basis_e import unpack,m
from paths_e import *
def contact_velocity(name):
    g,t,mag,u=unpack(name,True)
    a=g['gauss'][:,:,5:9]
    e,q=np.nonzero(a.sum(2)>0)
    A=a[e,q]
    nodes=g['e'][e]
    P=m.N[q]
    By=m.B[q,:,1]
    X=np.einsum('ij,ijk->ik',P,g['x'][nodes])
    j=np.floor((X[:,1]-.2)*12/20)
    oy=.2+(j[:,None]+(np.arange(4)+.5)/4)*20/12-X[:,1,None]
    # Local COMSOL weak-form inputs use SI. dy in mm, dt = 1 ms, so numeric velocity is m/s.
    pref=1.04e8*1.e-9*np.prod(m.h)/8
    def sample(z):
        return np.einsum('ij,ijk->ik',P,z[nodes])
    a,b=sample(u[298]),sample(u[299])
    signals=[]
    for k in range(300,1201):
        c=sample(u[k])
        vyx=1.5*c-2*b+.5*a
        a,b=b,c
        ff=1.+np.einsum('ij,ij->i',By,u[k,nodes,1])
        fx,fy,fz=vyx.T
        pn=pref*(A*np.maximum(0.,.36-X[:,1,None]-c[:,1,None]-oy*ff[:,None])**2).sum(1)*(1-.65*fy/np.sqrt(.03**2+fy**2))
        fr=-.52*pn/np.sqrt(fx**2+fz**2+.005**2)
        trx=fr*fx
        diss=-fr*(fx**2+fz**2)
        row=dict(ms=k,normal_N=pn.sum(),friction_N=trx.sum(),diss_W=diss.sum(),
                 err_N=pn.sum()-t[k,7],err_fr_N=trx.sum()-t[k,10],
                 err_low_N=pn[X[:,0]<50].sum()-t[k,8],err_diss_W=diss.sum()+t[k,11])
        for end,mask in [('lo',X[:,0]<50),('hi',X[:,0]>=50)]:
            part=pn*mask
            for var,val in dict(N=part.sum(),fr_N=trx[mask].sum(),pos=part@np.maximum(0,fx)*1e3,
                    neg=part@np.maximum(0,-fx)*1e3,diss_W=diss[mask].sum(),x_Nmm=part@X[:,0]).items():
                row[end+'_'+var]=val
        signals.append(row)
    keys=['err_N','err_low_N','err_fr_N','err_diss_W']
    err={k:max(abs(r[k]) for r in signals) for k in keys}
    print(name,err,flush=True)
    return signals,err
def report(name):
    s,e=contact_velocity(name)
    def integral(k,a,b):
        z=np.array([r[k] for r in s])[a-300:b-299]
        return (z[1:]+z[:-1]).sum()*.5
    rows=[]
    for i in range(6):
        for j,(lo,hi) in enumerate(zip([0,37,75,112],[37,75,112,150])):
            a=300+150*i+lo;b=300+150*i+hi
            for end in ['lo','hi']:
                def area(k):return integral(end+'_'+k,a,b)
                v=area('N')
                rows.append(dict(name=name,cycle=i+1,quarter=j+1,start_ms=a,end_ms=b,region=end,
                    load_share=v/integral('normal_N',a,b),load_mNs=v,friction_mNs=area('fr_N'),
                    loaded_center_ref_mm=area('x_Nmm')/v if v>1e-8 else None,
                    plus_mm_s=area('pos')/v if v>1e-8 else None,
                    back_mm_s=area('neg')/v if v>1e-8 else None,
                    avg_mm_s=(area('pos')-area('neg'))/v if v>1e-8 else None,diss_uJ=area('diss_W')*1.e3))
    for end in ['lo','hi']:
        q=[r for r in rows if r['quarter']==3 and r['region']==end]
        print(end,[(k,round(np.mean([r[k] for r in q]),5)) for k in ['load_share','friction_mNs','loaded_center_ref_mm','plus_mm_s','back_mm_s','avg_mm_s','diss_uJ']])
    assert max(e[k] for k in ['err_N','err_low_N','err_fr_N'])<.0001 and e['err_diss_W']<1.e-5
    folder=S/'contact'
    csv_file(folder/(name+'.csv'),rows)
    dump(folder/(name+'_errors.json'),e)
    csv_file(folder/(name+"_frames.csv"),s)
    return rows
if __name__=='__main__':
    for n in sys.argv[1:]:report(n)
