"""Orthographic technical views of the shipped STL triangles.
Use Python with numpy, numba, scipy, trimesh and Pillow. The two upper tools
are turned over around X to show the working faces, never mirrored in X.
"""
from pathlib import Path
import numpy as np, trimesh as tr
from PIL import Image
from numba import njit
from scipy.ndimage import gaussian_filter
from build import root,out,ref
art=root/"art"
art.mkdir(exist_ok=True)
colors=['#b5cbd3','#dce6e9','#107a70','#315694','#8a62ab','#db8628','#5b8087']
@njit
def raster(img,d,pts,idx,shades):
    h,w=d.shape
    for n in range(len(idx)):
        i,j,k=idx[n]
        x0,y0,z0=pts[i];x1,y1,z1=pts[j];x2,y2,z2=pts[k]
        a=x1-x0;b=x2-x0;c=y1-y0;e=y2-y0
        det=a*e-b*c
        if det>=-1e-9:continue
        for y in range(max(0,int(min(y0,y1,y2))),min(h,int(max(y0,y1,y2))+1)):
            for x in range(max(0,int(min(x0,x1,x2))),min(w,int(max(x0,x1,x2))+1)):
                k1=((x-x0)*e-(y-y0)*b)/det;k2=((y-y0)*a-(x-x0)*c)/det
                if k1>=-1e-7 and k2>=-1e-7 and (k1+k2)<=1.0000001:
                    z=z0+k1*(z1-z0)+k2*(z2-z0)
                    if z>d[y,x]:
                        d[y,x]=z
                        for s in range(3):img[y,x,s]=shades[n,s]

def render(lst,name,flip=False):
    a,b=np.radians([14,38])
    right=np.array([np.cos(a),np.sin(a),0.])
    eye=np.array([np.cos(b)*np.sin(a),-np.cos(b)*np.cos(a),np.sin(b)])
    up=np.cross(eye,right)
    mat=np.stack([right,-up,eye],axis=1)
    light=np.array([-.32,-.47,.825])
    if flip:mat=np.diag([1.,-1.,-1.])@mat
    data=[]
    for file,k in lst:
        t=tr.load_mesh(file)
        v=t.vertices@mat;n=t.face_normals@mat
        val=np.clip(.65+.34*np.maximum(0,n@light)+.095*n[:,2]+.18*n[:,1]*-1,.38,1.25)
        col=np.array(list(bytes.fromhex(colors[k][1:])))
        data.append((v,t.faces,val[:,None]*col))
    allv=np.vstack([row[0] for row in data])
    scale=21
    offset=allv.min(0)
    W,H=np.ceil(np.ptp(allv[:,:2],axis=0)*scale+32).astype(int)
    d=np.full((H,W),-5000,np.float32)
    img=np.full((H,W,3),255,dtype=np.float32)
    for v,i,c in data:
        pts=(v-offset)*scale+16
        raster(img,d,pts,i,c)
    shade=np.ones_like(d)
    # Cavity contrast from neighboring visible depths, no hidden edges.
    vis=(d>0)
    for sigma,wt in [(2,.22),(9,.28),(28,.13)]:
        norm=gaussian_filter(vis.astype('f'),sigma)
        avg=gaussian_filter(d*vis,sigma)/np.maximum(norm,1e-6)
        shade-=np.clip((avg-d)/sigma*.4,0,1)*wt*vis
    img*=shade[:,:,None]
    im=Image.fromarray(np.uint8(np.clip(img,0,255)))
    im.resize((W//2,H//2),Image.Resampling.LANCZOS).save(art/(name+'.png'))
    print(name,W//2,H//2,flush=True)
def main():
    for p in sorted(out.glob('*.stl')):
        key=p.stem[:2]
        render([(p,6 if key=='D1' else 0)],key,key in ['B2','C2','C3'])
    render([(out/'C1_sole.stl',0),(ref/'rear.stl',2),(ref/'front.stl',5),
        (ref/'board.stl',3),(ref/'cell.stl',4)],'inserts')
if __name__=='__main__':main()
