"""Two fixed orthographic views of material surfaces interpolated on deformed 3D Q1 elements."""
from replay19 import np, data, surfaces, mesh, Path, sha, S, TMP, CASES, put, read
from PIL import Image, ImageDraw
from scipy.spatial import ConvexHull
from numba import njit
from concurrent.futures import ProcessPoolExecutor
import sys

PPM=8
MATERIALS=['#ACCBD6','#008676','#E69B34','#9259AB','#2F5DAB']
INK='#18354C'
def folder(n):
    files=[Path(__file__),Path(__file__).with_name('replay19.py'),S/(n+'.npz')]
    key='_'.join(sha(f)[:8] for f in files)
    return TMP/'film19'/f'{n}_{key}'

@njit(cache=True)
def shade(pts,faces,image,base):
    h,w=image.shape[:2]
    Z=np.full((h,w),-1.e8)
    for k in range(len(faces)):
        i,j,l=faces[k]
        x,y,z=pts[i,0],pts[i,1],pts[i,2]
        dx,dy,dz=pts[j,0]-x,pts[j,1]-y,pts[j,2]-z
        ex,ey,ez=pts[l,0]-x,pts[l,1]-y,pts[l,2]-z
        det=dx*ey-dy*ex
        if abs(det)<1.e-8:continue
        a=dy*ez-dz*ey
        b=dz*ex-dx*ez
        light=(-.41*a-.48*b+.77*det)*(1 if det>0 else -1)/np.sqrt(a*a+b*b+det*det)
        value=.77+.27*max(0.,light)
        for py in range(max(0,int(y+min(0.,dy,ey))),min(h,1+int(y+max(0.,dy,ey)))):
            for px in range(max(0,int(x+min(0.,dx,ex))),min(w,1+int(x+max(0.,dx,ex)))):
                r=((px-x)*ey-(py-y)*ex)/det
                s=((py-y)*dx-(px-x)*dy)/det
                if r< -1.e-7 or s< -1.e-7 or r+s>1.0000001:continue
                v=z+r*dz+s*ez
                if v>Z[py,px]:
                    Z[py,px]=v
                    for ch in range(3):image[py,px,ch]=min(255.,value*base[ch])
                    image[py,px,3]=255
    for y in range(1,h-1):
        for x in range(1,w-1):
            if Z[y,x]>-1.e7 and min(Z[y-1,x],Z[y+1,x],Z[y,x-1],Z[y,x+1])< -1.e7:
                for ch in range(3):image[y,x,ch]=.59*base[ch]

RGB=[np.array(list(bytes.fromhex(c[1:])),dtype=float) for c in MATERIALS]
def view(g,f,side):
    # Screen right is +X. Upper camera looks from +Z, side camera from -Y.
    def proj(p):
        return np.column_stack([p[:,0],-p[:,1+side],-p[:,1] if side else p[:,2]])*PPM
    pos=[proj(a) for a in g]
    corners=np.vstack([a[:,:2].min(0) for a in pos])
    lo=np.floor(corners.min(0)/PPM).astype(int)-1
    hi=np.ceil(np.array([a[:,:2].max(0) for a in pos]).max(0)/PPM).astype(int)+1
    width,height=(hi-lo)*PPM
    buf=np.zeros((height,width,4),np.uint8)
    for k,p in enumerate(pos):
        p[:,:2]-=lo*PPM
        if k<3:shade(p,f[k],buf,RGB[k])
    im=Image.fromarray(buf)
    d=ImageDraw.Draw(im)
    for k in [3,4]:
        p=pos[k][:,:2]
        d.polygon(list(map(tuple,p[ConvexHull(p).vertices])),fill=MATERIALS[k],outline=INK,width=2)
    return im,lo,hi

def render(n):
    cache=folder(n);cache.mkdir(exist_ok=True,parents=True)
    p=cache/'frames.json'
    if p.exists():return n
    g,pos,cm,fwd,t,T=data(n)
    geo=surfaces(n,g)
    W=[k[0] for k in geo]+[mesh.grid(g,g[k]) for k in ['battery','pcb']]
    faces=[a[1] for a in geo]
    coords=[]
    for i,z in enumerate(pos):
        pts=[w@z for w in W]
        bounds=[]
        for side in (0,1):
            im,lo,hi=view(pts,faces,side)
            im.save(cache/f'{i:03}_{side}.png',compress_level=1)
            bounds.append([lo,hi])
        coords.append(bounds)
        if i%60==0:print(n,i,len(pos),flush=True)
    put(p,coords)
    return n

if __name__=='__main__':
    names=sys.argv[1:] or CASES
    with ProcessPoolExecutor(max_workers=3) as workers:
        for n in workers.map(render,names):print(n,'ready',flush=True)
