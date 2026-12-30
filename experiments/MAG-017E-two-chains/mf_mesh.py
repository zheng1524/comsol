"""Build an isolated coarse Q1 model of an unchanged fine design. Never alters E inputs."""
from mf_gate import *
from basis_e import m
from timing import spec,rig_id
from build import convert,template,replaceonce
from functools import lru_cache
import importlib.util,shutil
STAGE=MF/'maker'
@lru_cache(None)
def coarse():
    # Geometry.restore still reads the original high-resolution surfaces, poses and patches.
    ms=importlib.util.spec_from_file_location('mf_mapping',WORK/'mapping.py')
    c=importlib.util.module_from_spec(ms);ms.loader.exec_module(c)
    c.OUT=STAGE/'study';c.LOC=STAGE/'local'
    c.NGRID=np.array(race()['low_mesh']);c.h=(c.HI-c.LO)/c.NGRID
    c.B=c.N[:,:,None]/c.wt*(2*c.gc[None]-1)/c.h
    for p in (c.OUT,c.LOC,c.OUT/'lattice',c.OUT/'imports'):p.mkdir(exist_ok=True,parents=True)
    if not (c.OUT/'seeds.json').exists():shutil.copyfile(WORK/'study/seeds.json',c.OUT/'seeds.json')
    assert sha_file(c.OUT/'seeds.json')==sha_file(WORK/'study/seeds.json')
    assert (c.NGRID==[16,6,5]).all() and (m.NGRID==[32,6,8]).all()
    return c
def remesh(name):
    c=coarse();assert name[0]=='G'
    if name!='G0':assert c.lattice(name).exists()
    pose,a,r=m.restore(name);g=m.mesh(name)
    assert r['geometry']['ok'] and m.inspect(pose,a)['ok']
    source_manifest=WORK/'study/design'/(name+'.json')
    paired=c.OUT/'design'/(name+'.json');paired.parent.mkdir(exist_ok=True)
    if not paired.exists():shutil.copyfile(source_manifest,paired)
    assert sha_file(paired)==sha_file(source_manifest)
    t=c.build(name,freeze=(name=='G0'));w=c.mesh(name)
    assert t['key']==r['key'] and t['angles_deg']==pose['angles']
    np.testing.assert_array_equal(w['M'],g['M'])
    np.testing.assert_array_equal(w['axis'],g['axis'])
    assert abs(w['mass'].sum()-g['mass'].sum())<.01
    np.testing.assert_allclose(t['phases'],g['gauss'][:,:,:5].sum((0,1))*m.h.prod()/8,atol=.001,rtol=0)
    # Verify all FEM quadrature indices, including the four depth slices per octant.
    Fq=np.einsum('eia,qib->eqab',w['x'][w['e']],c.B)
    assert np.max(abs(Fq-np.eye(3)))<1e-10
    P=c.N@w['x'][w['e']]
    q=np.floor((P-c.LO-c.offset)/c.h*2).astype(int)
    np.testing.assert_array_equal(w['tb'][np.ravel_multi_index(q.transpose(2,0,1),c.NGRID*2)],w['gauss'])
    np.testing.assert_allclose(w['gauss'][:,:,5:9].mean(2),w['gauss'][:,:,:3].sum(2),atol=1e-11,rtol=0)
    reference=g['mass']@g['x']/g['mass'].sum()
    w['battery_markers_mm'],w['pcb_markers_mm']=[x[::13] for x in c.surfaces(pose)]
    w['shell_markers_mm']=c.edge(a[0])
    for label in ('battery','pcb','shell'):
        p=w[label+'_markers_mm']
        np.testing.assert_allclose(c.transfer(w,p)@w['x'],p+c.offset,atol=1.e-8,rtol=0)
    t.update(fine_mass_mg=g['mass'].sum(),fine_cm=reference,delta_cm_mm=t['cm']-reference,
         fine_vertices=len(g['x']),fine_hexes=len(g['e']),fine_table=m.sha(g['tb']),fine_lattice=sha_file(m.lattice(name)),
         fine_design_sha=sha_file(WORK/'study/design'/(name+'.json')),surface_hashes=r['hashes'],
         nominal=c.NGRID,spacing_mm=c.h,source_fixture_id=rig_id(),canonical=False,only_for_screening=True)
    assert t['key']==load_json(WORK/'study/imports'/(name+'.json'))['key']
    return w,t
def source(g,t):
    c=coarse()
    base=template(spec(),'hnlin')
    before=base
    # Keep all Y spacings and contact subdivisions. Change only material indexing in X/Z.
    for a,b in [('*64/102','*32/102'),('*16/26','*10/26'),('(i14*12+j14)*16+k14','(i14*12+j14)*10+k14')]:
        base=replaceonce(base,a,b)
    # Q1 cross terms scale with h_i h_j/4. Tail-energy factor is 8*6*gamma/sum(h^2).
    h=c.h*.001;h0=m.h*.001
    for (i,j),term in zip([(0,1),(0,2),(1,2)],['2.6562500000000002e-06','2.5898437499999998e-06','2.7083333333333334e-06']):
        assert abs(float(term)-h0[i]*h0[j]/4)<1e-16 and base.count(term)==3
        base=base.replace(term,format(h[i]*h[j]/4,'.17g'))
    gamma=48*c.S['hourglass'];scale=gamma/(h@h)
    assert abs(gamma/(h0@h0)-1130874.6335810211)<1.e-6 and base.count('1130874.6335810211')==9
    base=base.replace('1130874.6335810211',format(scale,'.17g'))
    assert sum(s!=t for s,t in zip(base.splitlines(),before.splitlines()))==21
    s=convert(base,'mixed')
    for tag in ('PROBE_TABLE','PROBE_SOLVER','EXPORT'):s=s.replace('// '+tag,'')
    x=g['x']*.001;e=g['e'];tb=g['tb']
    words=[str(len(x)),str(len(e)),str(len(tb)),'0.001','0.600']
    words.extend('%.17g'%v for v in x.ravel());words.extend(str(int(v)) for v in e.ravel())
    words.extend('%.17g'%v for v in g['axis']);words.append(str(tb.shape[1]))
    words.extend('%.17g'%v for v in np.r_[1000*g['rho'],g['M'].ravel(),np.deg2rad(t['angles_deg']),tb.ravel()])
    data=' '.join(words)
    s=replaceonce(s,'// INPUT','\n'.join('s.append("'+data[k:k+24000]+'");' for k in range(0,len(data),24000)))
    assert 'hnlin' in s and 'range(0,0.001,' in s and 't/0.060[s]' in s and 'body18' in s
    return s.encode('ascii')
def prepare(name):
    assert name in CASES or name.startswith('G_M_')
    path=MF/'prepared'/name
    start=time.time()
    g,info=remesh(name);java=source(g,info)
    path.mkdir(parents=True,exist_ok=True)
    if not (path/'Robot17.java').exists():
        (path/'Robot17.java').write_bytes(java)
        m.pack(path/'mesh.npz',**g)
        info.update(java_sha=sha_file(path/'Robot17.java'),mesh_sha=sha_file(path/'mesh.npz'),mapping_s=time.time()-start)
        dump(F/'inputs'/(name+'.json'),info,True)
    else:
        meta=load_json(F/'inputs'/(name+'.json'))
        assert meta['key']==info['key'] and meta['table']==info['table']
        assert meta['mesh_sha']==sha_file(path/'mesh.npz') and java==(path/'Robot17.java').read_bytes()
    print('coarse prep',name,info['hexes'],info['vertices'],info['mg'],info['delta_cm_mm'],info['relative_inertia'],flush=True)
    return path
if __name__=='__main__':
    check_core()
    for name in sys.argv[1:]:prepare(name)
