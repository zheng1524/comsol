"""Single native sensitivity trial. Separate budget and object, no feedback to finite differences."""
from moves import *
def prepare():
    parent=read(OUT/'selection.json')['selected']
    dirs=directions(parent,1)
    tag='control_test'
    if not (OUT/'design'/(tag+'.json')).exists():
        c=.42*np.array([t['coefficients'] for t in dirs['rows']])[:2].sum(0)
        x=Measure(parent);u,q,b,s=x.trial(c,True);geom=inspect(q,b)
        assert geom['ok'] and s['peak']<.20
        save(tag,q,b,geom,parent=parent,source='sensitivity test only',move=s);build(tag)
    m=mesh(parent);d=mesh(tag)
    z=d['tb']-m['tb']
    test=dict(name=parent,control=tag,density_max_mg_per_mm3=abs(z[:,:5]@m['rho']).max(),
        magnetization_max_Am=abs(z[:,1:3]@m['M']).max(),contact_max=abs(z[:,5:9]).max(),
        initial_centroid_derivative_mm=(d['mass']-m['mass'])@m['x']/m['mass'].sum(),
        zero_displacement_and_velocity_derivative=True,requested='Sensitivity / adjoint / ctrl15 / short terminal mass-weighted x, generalized alpha')
    assert min(test['density_max_mg_per_mm3'],test['magnetization_max_Am'],test['contact_max'])>0
    put(OUT/'sensitivity_input.json',test)
    return parent,tag
def probe():
    parent,tag=prepare()
    status('derivative_probe')
    r=solve('sensitivity',parent,.003,tag)
    # A 3 ms endpoint cannot validate the 4T and 8T objective or its time-history adjoint.
    put(OUT/'sensitivity.json',dict(at=now(),observed=r['state'],trace=r['trace'],verified_gradient=False,
        method='COMSOL directional differences',reservation=7,notes='6.1 transient sensitivity support lists BDF. The frozen production scheme uses generalized alpha. The 4T initial term, 8T history and full gradient check are not qualified by this test.'))
    status('derivative_checked')
if __name__=='__main__':
    with exclusive():probe()
