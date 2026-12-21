"""MAG-009 V2 | 3-D reference geometry, mm, +Y up, positive inside.

NumPy/SciPy numeric oracle only. No solver, autodiff, feasibility certificate,
or prescribed deformation. For fixed reference quadrature, K and phi0 can be
cached. Port the variable-dependent paths to the chosen autodiff backend.
"""
from pathlib import Path
import json
from math import comb
import numpy as np
from scipy.spatial import cKDTree
from scipy.sparse import csr_matrix
from scipy.spatial.transform import Rotation

ROOT = Path(__file__).resolve().parent / 'inputs'
SEEDS = {row['name']: row['geometry'] for row in
         json.loads((ROOT/'starts.json').read_text(encoding='utf-8'))['seeds']}
CFG = json.loads((ROOT/'config_007.json').read_text(encoding='utf-8'))
DIMS = np.array(CFG['module_xyz_mm'], dtype=float)
PORT = np.array(CFG['aperture_xz_mm'], dtype=float)


def rows(g):
    # The two innermost stations delimit the original linear bridge.
    return np.array(g['arms'][0] + g['arms'][2], dtype=float)


def centers(g):
    a = rows(g)
    origin = np.array([(a[0,0]+a[-1,0])/2, (a[:,1].min()+a[:,2].max())/2, 0.])
    axes = [3.*np.arange(-n, n+1) for n in (9,3,3)]
    return np.stack(np.meshgrid(*axes, indexing='ij'), axis=-1).reshape(-1,3) + origin


def zero(g):
    return dict(body=np.zeros(len(centers(g))), plus=np.zeros(26),
                minus=np.zeros(26), pose=np.zeros(6))


def envelope0(p, g):
    """An implicit margin, NOT a Euclidean signed distance."""
    a = rows(g)
    x,y,z = np.asarray(p).T
    b,t,w = (np.interp(x, a[:,0], a[:,i]) for i in (1,2,3))
    return np.minimum.reduce([x-a[0,0], a[-1,0]-x, y-b, t-y, w/2-np.abs(z)])


def kernel(p, g, radius=6.):
    """Fixed samples p are N x 3. K.T @ grad_phi gives the body VJP."""
    d = cKDTree(p).sparse_distance_matrix(cKDTree(centers(g)), radius,
                                         output_type='coo_matrix')
    r = np.clip(d.data/radius, 0., 1.)
    return csr_matrix(((1.-r)**4*(1.+4.*r), (d.row,d.col)), shape=d.shape)


def bernstein(s):
    return np.stack([comb(5,i)*s**i*(1.-s)**(5-i) for i in range(6)], axis=-1)


def component(p, g, index, q):
    """One connected sweep if lengths and both half-sizes stay positive.
    q: left/right end offsets; 6 coefficients each for cy, cz, hy and hz.
    A section moves in y,z independently of the section size in y,z.
    """
    x,y,z = np.asarray(p).T
    shape = np.asarray(g['cores'][index])
    left,right = shape[0,0]+q[0], shape[1,0]+q[1]
    if left >= right:
        raise ValueError('nonpositive core length')
    s = np.clip((x-left)/(right-left),0.,1.)
    # Lower-left, lower-right, upper-right, upper-left.
    yl = (1.-s)*shape[0,1] + s*shape[1,1]
    yu = (1.-s)*shape[3,1] + s*shape[2,1]
    dc_y,dc_z,dh_y,dh_z = (bernstein(s) @ np.asarray(q[2:]).reshape(4,6).T).T
    cy,cz = (yl+yu)/2+dc_y, dc_z
    hy,hz = (yu-yl)/2+dh_y, g['core_width']/2+dh_z
    return np.minimum.reduce([x-left, right-x, hy-np.abs(y-cy), hz-np.abs(z-cz)])


def package(p, g, pose):
    """Rigid package about its centre. Local -Y port travels with the package.
    pose = translation (mm) and rotation vector (radians); membrane inside CAD.
    """
    center = np.r_[g['bay'], -DIMS[2]/2] + DIMS/2
    local = (np.asarray(p) - center - pose[:3]) @ Rotation.from_rotvec(pose[3:]).as_matrix()
    x,y,z = local.T
    box = np.min(DIMS/2 - np.abs(local), axis=1)
    tunnel = np.minimum.reduce([PORT[0]/2-np.abs(x), PORT[1]/2-np.abs(z), -DIMS[1]/2-y])
    return box, tunnel


def fields(p, g, q):
    """Positive inside. Raw fields are independent. Check overlaps separately.
    The port is an unbounded ray-box to be intersected with the envelope.
    Do not differentiate through a binary threshold of any returned field.
    """
    phi = envelope0(p,g) + kernel(p,g) @ q['body']
    plus = component(p,g,0,q['plus'])
    minus = component(p,g,1,q['minus'])
    box,port = package(p,g,q['pose'])
    return dict(envelope=phi, plus=plus, minus=minus, box=box, port=port)


def check():
    for name,g in SEEDS.items():
        a = rows(g)
        q = zero(g)
        x,b,t,w = a.T
        p = np.vstack([np.column_stack([x,u,v]) for u,v in
                       [(t,x*0),(b,x*0),((b+t)/2,w/2),((b+t)/2,-w/2)]])
        assert sum(map(len,q.values())) == 989
        assert np.max(abs(fields(p,g,q)['envelope'])) < 1e-10
        # On each core check both end faces and the width at interior stations.
        for i,key in enumerate(('plus','minus')):
            poly = np.array(g['cores'][i])
            corners = np.column_stack([poly,np.zeros(4)])
            mid = np.r_[poly.mean(0),g['core_width']/2][None,:]
            assert np.max(abs(component(np.vstack([corners,mid]),g,i,q[key])))<1e-10
            thick = poly[[3,2],1]-poly[[0,1],1]
            v = (poly[1,0]-poly[0,0])*thick.mean()*g['core_width']
            assert abs(v-g['volumes'][i])<1e-8
        # Exact integral of seed envelope, excluding CAD, both cores and aperture.
        h = t-b
        env = np.diff(x) @ (h[:-1]*(2*w[:-1]+w[1:])+h[1:]*(w[:-1]+2*w[1:]))/6
        opening = np.prod(PORT)*(g['bay'][1]-np.mean(np.array(g['arms'][1])[:,1]))
        gel = env - opening - np.prod(DIMS) - sum(g['volumes'])
        assert abs(gel-4680.) < 1e-8 and abs(sum(g['volumes'])-1404.) < 1e-8
        cx,cy = g['bay']
        probe = np.array([[cx+9,cy-0.1,0],[cx+9,cy-0.1,5],[cx+9,cy+1,0]])
        box,port = package(probe,g,q['pose'])
        assert np.all((box>0)==[False,False,True]) and np.all((port>0)==[True,False,False])
        # Zero design agrees between faces as well as at the original stations.
        xs = (x[1:]+x[:-1])/2
        ts = (t[1:]+t[:-1])/2
        sample = np.column_stack([xs,ts,0.*xs])
        assert np.max(abs(envelope0(sample,g)))<1e-10
        assert np.min(kernel(sample,g).sum(axis=1))>0
        print(f'{name}: 931 + 26 + 26 + 6; gel {gel:.4f}; cores {sum(g["volumes"]):.4f} mm^3')
    print('Reference geometry checks only. No dynamics or physical gradients.')


if __name__=='__main__':
    check()
