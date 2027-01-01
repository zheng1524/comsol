"""K1 prototype tooling, millimetres. No transient solver, no printer scaling.
Origin and signs use MAG-020 world axes, with Z referenced to the design datum.
Run with Python 3.13, numpy, manifold3d 4.0 and trimesh 5.2 (scipy recommended).
Optionally pass the MAG-020/results/design directory to validate against K1.npz.
"""
from pathlib import Path
import hashlib, itertools, json, math, sys
import numpy as np
from manifold3d import Mesh, Manifold as Man, Error
import trimesh as tr

root=Path(__file__).resolve().parents[1]
out=root/'STL'
ref=root/'reference'
S=6.0                 # split at 5.35 mm above the feet
FIT=.12               # radial / each side. Not a printer shrink adjustment
R=1.35
H=11.292126189607583
cores=[(21.,7.25,6.75,3.61399344572113),(75.,8.,6.8,3.2790625013069743)]
a0=[44.19795631765649,-152.41499105482006]

def ease(x,a,b):
    t=np.clip((x-a)/(b-a),0.,1.)
    return t*t*(3-2*t)
def body(x):
    rear=1.-ease(x,22.5,30.)
    front=ease(x,65.,75.)
    waist=ease(x,49.5,55.)*(1.-ease(x,58.,65.))
    floor=1.46-.81*(rear+front)+.91*waist
    width=8.70+.79*(rear+front)-1.17*waist
    roof=H+.7*(1.-ease(x,26.,35.)+ease(x,62.,71.))-.65*waist
    return width,floor,roof

def crosscheck(d):
    data=json.loads((d/'K1.json').read_text(encoding='utf8'))
    a=np.load(d/'K1.npz',allow_pickle=False)['a']
    np.testing.assert_allclose(data['pose']['Q'],[[56,5.8,0],[40,5,0]])
    np.testing.assert_allclose(data['pose']['angles'],a0)
    np.testing.assert_allclose(data['pose']['tilt_deg'],[0,0])
    x,z,w=np.ogrid[-1:101.1:.5,-1:19.1:.5,-13:13.1:.5]
    def fun(dx,dy,dz):
        u,v,t=dx+R,dy+R,dz+R
        return R-np.sqrt(np.maximum(u,0)**2+np.maximum(v,0)**2+np.maximum(t,0)**2)-np.minimum(np.maximum(np.maximum(u,v),t),0)
    b,f,h=body(x)
    res=[]
    for i in range(3):
        if i==0: aa=fun(abs(x-50.)-39.,np.maximum(f-z,z-h),abs(w)-b)
        else:
            c,l,k,o=cores[i-1]
            aa=fun(abs(x-c)-l,abs(z-k)-o,abs(w)-6.95)
        err=float(np.max(abs(aa-a[i])))
        assert err<1.e-10
        res.append(err)
    return dict(lattice_max_abs_error_mm=res,source_sha256=hashlib.sha256((d/'K1.npz').read_bytes()).hexdigest())

def loft(cx,hx,section):
    # Sweep rounded sections normal to X. End transitions have spherical corners.
    # The front, rear and waist use the same analytic functions as seed20.py.
    n=14
    e=np.linspace(0,np.pi/2,n+1)
    a=cx-hx+R
    b=cx+hx-R
    spans=np.array([22.5,26,30,35,49.5,55,58,62,65,71,75]) if hx>25 else np.array([])
    u=np.unique(np.round(np.r_[a-R*np.cos(e),np.linspace(a,b,math.ceil((b-a)/.22)+1) if hx>25 else [a,b],spans,b+R*np.sin(e)],8))
    pts=[]
    for x in u:
        w,lo,hi=section(x)
        r=math.sqrt(max(0.,R*R-max(0.,abs(x-cx)-hx+R)**2))
        if abs(x-cx)>=hx-1e-7:r=0.
        for q,(y,z) in enumerate(((w-R,hi-R),(R-w,hi-R),(R-w,lo+R),(w-R,lo+R))):
            for t in e+q*np.pi/2:
                pts.append((x,y+r*math.cos(t),z+r*math.sin(t)))
    m=4*(n+1)
    l=np.arange(len(pts)-m)
    j=l-l%m+(l+1)%m
    last=len(pts)-m
    faces=np.vstack((np.c_[l,j,j+m],np.c_[l,j+m,l+m],
        [[0,2*(n+1),n+1],[0,3*(n+1),2*(n+1)]],
        last+np.array([[0,n+1,2*(n+1)],[0,2*(n+1),3*(n+1)]])))
    p,k=np.unique(np.array(pts,dtype='f4'),axis=0,return_inverse=True)
    f=k.ravel()[faces]
    f=f[(f[:,0]!=f[:,1])&(f[:,1]!=f[:,2])&(f[:,0]!=f[:,2])]
    v=Man(Mesh(p.astype('f4'),np.ascontiguousarray(f,'u4'))).simplify(1e-5)
    assert v.status()==Error.NoError and v.volume()>0
    return v

def block(x0,y0,z0,x1,y1,z1):
    return Man.cube((x1-x0,y1-y0,z1-z0)).translate((x0,y0,z0))
def bore(x,y,d,z0=-25,z1=25,n=64):
    return Man.cylinder(z1-z0,d/2,d/2,n).translate((x,y,z0))
def holes(m,lst):
    for x,y,d in lst: m=m-bore(x,y,d)
    return m
def core(i,fit=0):
    c,l,k,o=cores[i]
    return loft(c,l+fit,lambda x:(6.95+fit,k-o,k+o))
def board(f=0):
    return block(31-f,-6.5-f,3.,49+f,6.5+f,7.)
def cell(f=0):
    return bore(56,0,10.+2*f,4.55,7.05,144)
def reg(kind,z1,z2):
    if kind=='body':
        dims=(100,20)
        pins=[(5,10,3.2),(95,-6,3.2)]
        screws=[(x,y,3.6) for x in [12,50,88] for y in [-15.5,15.5]]
    else:
        dims=(60,16)
        pins=[(5,7,3.2),(55,-4,3.2)]
        screws=[(x,y,3.6) for x in [13,47] for y in [-12,12]]
    return holes(block(0,-dims[1],z1,dims[0],dims[1],z2),pins+screws)

def make():
    envelope=loft(50,39,body)
    inserts=[core(0),board(),cell(),core(1)]
    targets=[envelope,*inserts]
    refs=dict(zip(['body','rear','board','cell','front'],targets))
    v=[s.volume() for s in targets]
    assert abs(v[0]-sum(v[1:])-10400)<52 and all(abs(v[i]-1400)<7 for i in [1,4])
    # A separate relief tool registers all inserts against local support floors.
    # Side play is intentionally excluded from the rigid parts, filled on casting.
    pos=[core(0,FIT),board(FIT),cell(FIT),core(1,FIT)]
    lower=reg('body',-5,S)-envelope
    tool=reg('body',S,13)
    for o in pos:tool=tool+o
    shell=block(0,-20,-5,100,20,17)-envelope
    ports=[(12.35,0),(29.65,0),(51,5.6),(51,-5.6),(64,0),(86,0)]
    for x,y in ports:
        probe=bore(x,y,1.5,S-.4,S+.4)
        assert min(probe.min_gap(s,1) for s in [*pos,shell])>.45
    tool=holes(tool,[(x,y,1.5) for x,y in ports])
    cap=reg('body',S,17)-envelope
    cap=holes(cap,[(56.5,0,4.0)]+[(x,y,1.5) for x in (13.5,86.5) for y in (-5,5)]
                     +[(26.,0.,1.5),(72.,0.,1.5)])
    # One paired two-cavity tool, with separate sprues and vents.
    cd=reg('core',-8,0)
    cu=reg('core',0,8)
    for i,x in enumerate([17,42]):
        c,l,k,o=cores[i]
        s=inserts[i*3].translate((x-c,0,-k))
        cd=cd-s
        cu=holes(cu-s,[(x,0,4.5),(x-4.2,-4,1.8),(x+4.2,4,1.8)])
    # Open wells in order of increasing depth and an asymmetric corner chamfer.
    test=block(0,0,0,64,28,6)
    for x,t in zip([4,24,44],[1.5,2.,3.]):
        test=test-block(x,10,6-t,x+16,24,7)
    test=holes(test,[(x,5,d) for x,d in zip([6,16,26,36,46,56],[3.10,3.20,3.30,1.50,1.80,4.0])])
    test=test-block(-3,-3,-2,3,3,8).rotate((0,0,45))
    # Lift clear before applying the magnetic field, including the static preload.
    frame=block(0,-20,0,100,20,3.5)-block(10.6,-9.89,-1,89.4,9.89,5)
    for x in [21.,40.,50.,56.,75.]:
        for sign in [-1,1]:
            frame=frame-block(x-.32,(13.5 if x==50 else 16),-1,x+.32,21,5).scale((1,sign,1))
    for x in [0,100]: frame=frame-block(x-4,-.32,-1,x+4,.32,5)
    frame=frame-bore(95,11,3.)
    tools=dict(A0_coupon=test,B1_core_base=cd,B2_core_lid=cu,
               C1_sole=lower,C2_pocket_former=tool,C3_back_lid=cap,D1_start_frame=frame)
    # Z-monotonicity follows analytically from rounded sections. At every X the
    # flat side zone contains S, so both halves withdraw vertically.
    xx=np.linspace(11,89,5001)
    _,fl,rf=body(xx)
    assert max(fl+R)<S<min(rf-R)
    for _,_,k,o in cores: assert k-o+R<S<k+o-R

    for name,solid in refs.items():
        if name!='body':assert (solid-envelope).volume()<1.e-5
    gaps={a+'_'+b:a1.min_gap(b1,10) for (a,a1),(b,b1) in itertools.combinations(
        [('outside',shell)]+list(refs.items())[1:],2)}
    assert min(gaps.values())>1.49
    checks={'nominal_cavity_volumes_mm3':dict(zip(refs,v)),'net_body_silicone_mm3':v[0]-sum(v[1:]),
            'insert_gaps_mm_capped_at_10':gaps,'split_Z_design_mm':S,'split_height_from_soles_mm':S-.65,
            'pin_bore_mm':3.2,'bolt_bore_mm':3.6,'pocket_xy_allowance_per_side_mm':FIT,
            'press_clearance_to_cavity_surface_mm':min(s.min_gap(shell,10) for s in pos),
            'first_pour_mm3_excl_overflow':(envelope^block(0,-20,-5,100,20,S)).volume()-sum(
            (s^block(0,-20,-5,100,20,S)).volume() for s in pos)}
    checks['second_pour_mm3_excl_overflow']=checks['net_body_silicone_mm3']-checks['first_pour_mm3_excl_overflow']
    for a,b in [(cd,cu),(lower,cap),(lower,tool)]:
        assert abs((a^b).volume())<1e-5
    return tools,refs,checks

def export(d,name,obj):
    dest=d/(name+'.stl')
    assert obj.status()==Error.NoError
    mesh=obj.to_mesh()
    tm=tr.Trimesh(vertices=mesh.vert_properties[:,:3],faces=mesh.tri_verts,process=True)
    tm.export(dest)
    r=tr.load_mesh(dest,process=True)
    ok=r.is_watertight and r.is_winding_consistent and r.volume>0 and r.body_count==1
    print(name, r.bounds[0].round(3),r.extents.round(3),r.volume.round(2),len(r.faces),'PASS' if ok else 'FAIL',flush=True)
    assert ok and abs(r.volume-obj.volume())<.01
    scan=Man(Mesh(np.array(r.vertices,dtype="f4"),np.array(r.faces,dtype="u4")))
    zz=np.arange(r.bounds[0,2]+.025,r.bounds[1,2],.05)
    areas=[scan.slice(z).area() for z in zz]
    assert len(areas)>0 and min(areas)>0
    return dict(xy_slices_at_50um=len(areas),min_slice_area_mm2=round(min(areas),6),size_mm=r.extents.round(5).tolist(),volume_mm3=float(r.volume),faces=len(r.faces),
        one_connected_closed_mesh=bool(ok),sha256=hashlib.sha256(dest.read_bytes()).hexdigest())

if __name__=='__main__':
    out.mkdir(exist_ok=True);ref.mkdir(exist_ok=True)
    extra=crosscheck(Path(sys.argv[1])) if len(sys.argv)>1 else {}
    tools,refs,res=make()
    res.update(extra)
    print(json.dumps(res,indent=2))
    for group,d in [(tools,out),(refs,ref)]:
        res[d.name]={k:export(d,k,t) for k,t in group.items()}
    (root/'geometry-check.json').write_text(json.dumps(res,indent=2)+'\n',encoding='utf8')
