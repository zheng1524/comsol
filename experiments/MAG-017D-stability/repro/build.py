"""Generate an isolated fixed-rig forward problem. No old queue, no remapping of its states."""
from sphere import *
from first import convert
from timing import DT_MS,SAMPLE_MS,END_S,environment,rig_id
import argparse, hashlib, json
def sha(a):
    return hashlib.sha256(np.ascontiguousarray(a).tobytes()).hexdigest()
def equations(cfg):
    """COMSOL variables as strings. Coordinates and displacements are SI numerical values."""
    require_fixed(cfg)
    q=source()
    eq={'cy10':f't/{T:.3f}[s]','ph18':'2*pi*max(0,cy10-2)+pi/2',
        'ms180':'-cos(ph18)','ms181':'sin(ph18)','ms182':'0'}
    for i,(v,u) in enumerate(zip('xyz','uvw')):
        eq['rr18'+str(i)]=f'{v}/1[m]+{u}-({q[i]:.17g})'
    eq['rad18']='sqrt(rr180^2+rr181^2+rr182^2)'
    eq['amp18']=f'({C:.17g})/rad18^3'
    for i in range(3):eq[f'nh18{i}']=f'rr18{i}/rad18'
    eq['proj18']='+'.join(f'nh18{i}*ms18{i}' for i in range(3))
    for i in range(3):
        eq[f'field{i}']=f'amp18*(3*proj18*nh18{i}-ms18{i})'
        for j in range(3):
            eq[f'gb18{i}{j}']=f'3*amp18/rad18*(proj18*({int(i==j)}-5*nh18{i}*nh18{j})+nh18{i}*ms18{j}+ms18{i}*nh18{j})'
    return eq
def force_eq():
    """Reference volume f = G^T [FM0 - chi * (B.n) n]."""
    eq={}
    for i in range(3):
        eq[f'fm18{i}']=f'ff{i}0*mx18+ff{i}1*my18'
        eq[f'bat18{i}']=f'-chi10*nb10*ba15{i}/len10'
    for j in range(3):
        eq[f'hard18{j}']='+'.join(f'gb18{i}{j}*fm18{i}' for i in range(3))
        eq[f'ind18{j}']='+'.join(f'gb18{i}{j}*bat18{i}' for i in range(3))
        eq[f'body18{j}']=f'hard18{j}+ind18{j}'
    return eq
def java_vars(eq):
    return '\n'.join(f'    v("{k}","{v}");' for k,v in eq.items())
def replaceonce(s,a,b):
    if s.count(a)!=1: raise ValueError('unexpected template: '+a)
    return s.replace(a,b)
def template(cfg,newton="auto"):
    s=(ROOT/'source/Robot17.java.in').read_text('ascii')
    if newton not in ('auto','hnlin'):raise ValueError('Unknown solver')
    if newton=='hnlin':
        s=replaceonce(s,'sf.feature("fc").set("dtech","auto");sf.feature("fc").set("initstep",1.);',
                         'sf.feature("fc").set("dtech","hnlin");')
    s=replaceonce(s,'    // FIXED_FIELD' ,java_vars(equations(cfg)))
    s=replaceonce(s,'__OUTPUT_STEP__',f'{SAMPLE_MS/1000:.3f}')
    # The original stress already contains the two infinitesimal probe derivatives.
    # Copy the same terms into the body force. No second rotation torque is added.
    before='    String[] weak=new String[3];'
    probe='''    v("mx18","ma14+probe17a*("+dm17[0]+")*a14q1+probe17b*("+dm17[2]+")*a14q2");
    v("my18","mb14+probe17a*("+dm17[1]+")*a14q1+probe17b*("+dm17[3]+")*a14q2");'''
    s=replaceonce(s,before,probe+'\n'+java_vars(force_eq())+'\n'+before)
    before='v("gap10","y/1[m]+v");'
    s=replaceonce(s,before,'''    for(int i=0;i<3;i++) weak[i]+="-body18"+i+"*test("+u[i]+")";
    '''+before)
    # Separate records leave the original 22 columns intact.
    bb='    double[] tt=m.sol("sol").getPVals();'
    cols=['hard180','hard181','hard182','ind180','ind181','ind182']+[f'a14q{k}*field{j}' for k in (1,2) for j in range(3)]
    cols+=['if(rad18<=0.025,1,0)']
    s=replaceonce(s,bb,bb+'\n    double[][] mf=result("mag18","IntVolume",null,'+','.join('"'+expr+'"' for expr in cols)+');\n'+
        '    for(int i=0;i<tt.length;i++){String line="MAG "+tt[i];for(double[] a:mf)line+=" "+a[i];out(line);}')
    return s
def validate_lattice(g):
    """Coordinates must refer to the shared design domain, never the current centroid."""
    from verify_points import basis
    ids=g['ids']
    axes=[np.linspace(a,b,n) for a,b,n in [(-1,101,33),(-1,19,7),(-13,13,9)]]
    full=np.stack(np.meshgrid(*axes,indexing='ij'),-1).reshape(-1,3)
    if ids.min()<0 or ids.max()>=len(full) or np.any(np.diff(ids)<=0):raise ValueError('node ids')
    np.testing.assert_allclose(g['x'],full[ids]+[0.,1.2,0.],atol=1.e-10,rtol=0)
    if g['tb'].shape!=(12288,10) or not np.isfinite(g['tb']).all():raise ValueError('material table')
    N,D,h=basis()
    xyz=g['x'][g['e']]
    F=np.einsum('eia,qib->eqab',xyz,D)
    if np.max(abs(F-np.eye(3)))>1e-9:raise ValueError('background cell')
    pts=np.einsum('eia,qi->eqa',xyz,N)
    ijk=np.floor(2*(pts-[-1,.2,-13])/h).astype(int)
    weights=g['tb'][np.ravel_multi_index(ijk.transpose(2,0,1),(64,12,16))]
    np.testing.assert_array_equal(g['gauss'],weights)
    rho=np.array([1.07,1.876,1.876,500/(np.pi*25*2.5),802/936])
    np.testing.assert_allclose(g['rho'],rho,atol=1e-12,rtol=1e-12)
    mass=np.bincount(g['e'].ravel(),((weights[:,:,:5]@rho*np.prod(h)/8)@N).ravel())
    np.testing.assert_allclose(mass,g['mass'],atol=1e-9,rtol=1e-10)
    if abs(mass.sum()-17682.8)>.01:raise ValueError('mass budget')
    volumes=weights[:,:,:5].sum((0,1))*h.prod()/8
    np.testing.assert_allclose([volumes[0],sum(volumes[1:3])],[10400,2800],rtol=0,atol=.001)
    if min(volumes[1:3])<349.999:raise ValueError('small core')
    np.testing.assert_allclose(np.linalg.norm(g['axis']),1.,atol=1e-10)
    return volumes
def geometry(meshpath=None,record=None):
    ref=json.loads((ROOT/'data/reference_static.json').read_text())
    with np.load(meshpath or ROOT/'data/B1_mesh.npz',allow_pickle=False) as f:g=dict(f)
    vol=validate_lattice(g)
    if record:
        if not meshpath:raise ValueError('paired mesh and import record required')
        ref=json.loads(Path(record).read_text(encoding='utf-8-sig'))
        if ref.get('id')=='B1':
            b1ref=json.loads((ROOT/'data/reference_static.json').read_text())
            if ref['key']!=b1ref['key'] or sha(g['tb'])!=b1ref['table']:raise ValueError('original B1 identity mismatch')
            for k,n in [('x','coordinates'),('e','connectivity'),('M','M')]:
                if sha(g[k])!=b1ref[n]:raise ValueError('unverified B1 '+k)
        if not ref.get('key') or not ref.get('id') or ref['table']!=sha(g['tb']):raise ValueError('mapping record')
        np.testing.assert_array_equal(g['M'],ref['M_A_m'])
        np.testing.assert_allclose(g['axis'],ref['axis'],atol=1e-10,rtol=0.)
        np.testing.assert_allclose(vol,ref['phases'],atol=1e-6,rtol=0.)
        np.testing.assert_allclose(g['mass']@g['x']/g['mass'].sum(),ref['cm'],atol=1e-6,rtol=0.)
    else:
        for k,n in [('x','coordinates'),('e','connectivity'),('M','M')]:
            if sha(g[k])!=ref[n]:raise ValueError('unverified B1 '+k)
        if meshpath and sha(g['tb'])!=ref['table']:raise ValueError('expected original MAG-017C B1 table')
        if not meshpath and sha(g['tb'])!='afcd36a33ff216746c61da7fe543a9d3625a0b73d7249f3d851203a251ad497f':raise ValueError('offline B1 table mismatch')
    ang=np.deg2rad(ref['angles_deg'])
    np.testing.assert_allclose(g['M'],105000*np.column_stack((np.cos(ang),np.sin(ang))),atol=1.e-7,rtol=0)
    return g,ref
def build(out,cfg,meshpath=None,record=None,newton="auto"):
    require_fixed(cfg)
    g,ref=geometry(meshpath,record)
    s=convert(template(cfg,newton),'mixed')
    for key in ('PROBE_TABLE','PROBE_SOLVER','EXPORT'):s=s.replace('// '+key,'')
    tb=g['tb'];x=g['x']*.001;e=g['e']
    words=[str(len(x)),str(len(e)),str(len(tb)),f'{DT_MS/1000:.3f}',f'{END_S:.3f}']
    words.extend('%.17g'%v for v in x.ravel());words.extend(str(int(v)) for v in e.ravel())
    words.extend('%.17g'%v for v in g['axis']);words.append(str(tb.shape[1]))
    words.extend('%.17g'%v for v in np.r_[1000*g['rho'],g['M'].ravel(),np.deg2rad(ref['angles_deg']),tb.ravel()])
    data=' '.join(words)
    s=replaceonce(s,'// INPUT','\n'.join('s.append("'+data[k:k+24000]+'");' for k in range(0,len(data),24000)))
    out=Path(out)
    out.mkdir(exist_ok=False,parents=True)
    java=s.encode('ascii')
    (out/'Robot17.java').write_bytes(java)
    packed=out/'audit_mesh.npz'
    np.savez_compressed(packed,**g)
    meta=dict(cfg=cfg,newton=newton,angles_deg=ref['angles_deg'],fixture=environment(),fixture_id=rig_id(),design=ref.get('id','B1'),
        sha_audit_mesh=hashlib.sha256(packed.read_bytes()).hexdigest(),sha_java=hashlib.sha256(java).hexdigest(),sha_table=sha(tb),canonical=sha(tb)==ref['table'],
        key=ref['key'],dt_s=DT_MS/1000,end_s=END_S,period_s=T,Br_T=BR,radius_m=R)
    (out/'manifest.json').write_text(json.dumps(meta,indent=2),encoding='utf-8')
    return meta
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('out',help='new directory for Robot17.java')
    p.add_argument('--mesh',help='local/MAG-017C B1_mesh.npz with canonical hash')
    p.add_argument('--record',help='017C-style validated design import JSON for a non-B1 design')
    a=p.parse_args()
    print(build(a.out,spec(),a.mesh,a.record))
