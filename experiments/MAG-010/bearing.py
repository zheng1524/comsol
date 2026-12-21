"""Locate the reaction on the reference surface independently of the objective."""
from lab import *
from mechanics import arrays,elastic,loads,bonds
from boundary import kernel

def support(m,d):
    """Attribute normal impulses to quadrature points, including nodal approach damping."""
    W=m.W
    A=arrays(m)
    rx=m.P[:,0]
    series=[];maps=[]
    for i in range(160,321):
        x,v,r=[d[k][i] for k in ('x','v','R')]
        field,gravity=loads(i*STRIDE)
        f=np.zeros_like(x);normal=np.zeros(len(x))
        elastic(x,v,*A[:7],field,f,normal)
        bonds(x,v,r,m.bond,m.local,m.Is,field,f)
        vy=v[:,1]+DT*(f[:,1]/m.mass-gravity)
        damp=1-.65*vy/np.sqrt(.03**2+vy**2)
        y=x[m.cells,1]@m.N.T
        p=(KW*W*np.maximum(EPS-y,0.)**2*(damp[m.cells]@m.N.T)).ravel()
        assert abs(p.sum()-normal@damp)<1.e-8
        maps.append(p)
        series.append([p.sum(),p[rx<23].sum(),p@rx, y[m.W>.5*m.dv].min()])
    return np.array(series),np.array(maps[:-1]).reshape(4,40,-1).mean(0)

def bearing(tag):
    target=OUT/'support'/(tag+'.npz')
    if target.exists():
        with np.load(target) as f:return dict(f)
    name=tag.split('_')[0]
    m=Grid(name).design(params(tag))
    d=checkpoint(tag,m)
    times,fields=support(m,d)
    density=fields.mean(0)
    # Rank only by load carried through each RBF support.
    weights=m.K.T@density
    order=np.argsort(-weights)
    end=np.searchsorted(np.cumsum(weights[order]),.98*weights.sum())+1
    selected=np.sort(order[:end])
    result=dict(time=times,indices=selected,influence=weights/weights.sum(),
        locations=centers(m.g)[selected],xbin=np.arange(49.),
        load_x=np.array([np.histogram(m.P[:,0],bins=np.arange(49.),weights=f)[0] for f in fields]),
        load_xz=np.histogram2d(m.P[:,0],m.P[:,2],bins=[np.arange(49.),np.arange(-9.,10.)],weights=density)[0],
        mass=m.total,phase_fraction=fields.sum(1)/(m.total*.00981))
    target.parent.mkdir(parents=True,exist_ok=True)
    np.savez_compressed(target,**result)
    return result

if __name__=='__main__':
    for tag in ('U0_0','U0_3','H12p_0'):
        a=bearing(tag)
        print(tag,len(a['indices']),a['influence'][a['indices']].sum(),np.mean(a['phase_fraction']))
        print(np.round(a['load_x'].mean(0),1))
