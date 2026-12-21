"""Orthographic drawings of the actual hard surfaces and field sections."""
from functools import lru_cache
import os,math
import numpy as np
from PIL import Image,ImageDraw,ImageFont,ImageColor
from mapping import SEEDS,DIMS,bay,zero,parts,rows,OUT
from boundary import refskin,skin,patches,component_xyz,lin
from tangent import face_data
from solid_audit import labels
from trials import qload

INK='#102D40'
MUTE='#476274'
TEAL='#00796F'
POS='#D85D32'
NEG='#366CB5'
CASE='#394D66'
BODY='#76C6C3'
BG='#F4F8F9'
LINE='#CADADF'
WHITE='#FFFFFF'
YELLOW='#FFCC66'
PALETTE=[WHITE,BODY,POS,NEG,CASE,WHITE]
PIXELS=8.3

def rgb(c):
    return np.array(ImageColor.getrgb(c))
@lru_cache(None)
def font(size,bold):
    env='MAG_FONT_BOLD' if bold else 'MAG_FONT'
    path=os.environ.get(env,'C:/Windows/Fonts/'+('msyhbd.ttc' if bold else 'msyh.ttc'))
    return ImageFont.truetype(path,size)

class Page:
    def __init__(self,w,h,scale=2,fill=WHITE):
        self.s=scale
        self.image=Image.new('RGB',(int(w*scale),int(h*scale)),fill)
        self.draw=ImageDraw.Draw(self.image)
    def text(self,x,y,s,size=18,fill=INK,b=False,anchor='lm'):
        self.draw.text((round(x*self.s),round(y*self.s)),s,font=font(round(size*self.s),b),fill=fill,anchor=anchor)
    def line(self,p,color=LINE,w=1):
        self.draw.line([tuple(a) for a in np.rint(np.array(p)*self.s).astype(int)],fill=color,width=max(1,round(w*self.s)),joint='curve')
    def box(self,x,y,w,h,fill,r=0):
        self.draw.rounded_rectangle([round(a*self.s) for a in (x,y,x+w,y+h)],radius=round(r*self.s),fill=fill)
    def dot(self,x,y,r,c):
        self.draw.ellipse([round(a*self.s) for a in (x-r,y-r,x+r,y+r)],fill=c)
    def poly(self,p,fill):
        self.draw.polygon([tuple(v) for v in np.rint(np.array(p)*self.s).astype(int)],fill=fill)
    def final(self):
        return self.image.resize(tuple(round(v/self.s) for v in self.image.size),Image.Resampling.LANCZOS)

def design(tag):
    return qload(OUT/'designs'/(tag+'.json'))

@lru_cache(None)
def mesh(name):
    env=refskin(name,.62)
    core=patches(lin(0,1,.036),lin(-1,1,.15),lin(-1,1,.13))
    case=patches(lin(-1,1,.08),lin(-1,1,.17),lin(-1,1,.095))
    return [env,core,core,case]

def shape(name,q):
    g=SEEDS[name]
    c,Q,_=bay(g,q['pose'])
    r=mesh(name)
    return [skin(g,r[0][0],q['body']),
            component_xyz(g,0,q['plus'],r[1][0]),
            component_xyz(g,1,q['minus'],r[2][0]),
            (r[3][0]*DIMS/2)@Q.T+c]

def project(a,b):
    # Viewer looks toward the origin from +X,+Y,+Z. +Y is up.
    c,s=math.cos(a),math.sin(a)
    d,h=math.cos(b),math.sin(b)
    return np.array([[c,0,-s],[s*h,-d,c*h],[d*s,h,c*d]]).T

def heat(v):
    u=abs(v).clip(0,1)**.70
    base=np.array([241,242,232])
    return ((1-u[:,None])*base+u[:,None]*np.where((v<0)[:,None],[29,87,169],[214,65,27]))

def scene(page,name,coords,cx,cy,mode='shell',values=None):
    # Rasterize opaque visible triangles, using depth sorting per shell/insert.
    mat=project(.36,.37) if values is None else project(.15,-.35)
    orient=mesh(name)
    origin=np.array([23.2,6.5,0])
    for i,a in enumerate(coords):
        if mode=='shell' and i>0:break
        if mode=='inside' and not i:continue
        tri=orient[i][1]
        p,n,w=face_data(a,tri)
        v=a@mat
        coord=np.rint(((v[:,:2]-(origin@mat)[:2])*PIXELS+np.array([cx,cy]))*page.s).astype('i4')
        z=n@mat[:,2]
        ix=np.flatnonzero(z>1.e-6)
        ix=ix[(p[ix]@mat[:,2]).argsort()]
        polys=coord[tri[ix]]
        if values is None:
            light=np.array([-.34,.86,.38])
            lam=.70+.29*np.maximum(0,n[ix]@light)+.095*z[ix]+.045*(p[ix,1]-6)/7.
            col=rgb(PALETTE[i+1])*lam[:,None]
            col+=np.maximum(n[ix,1],0)[:,None]*np.array([27,22,20])
            if mode=='ghost' and not i:col=.33*col+.67*255
        else:
            col=heat(values[i][ix])
            col*=np.minimum(1,.915+.055*z[ix,None]+.06*n[ix,1,None])
        colors=col.clip(0,255).astype('u1').tolist()
        for poly,color in zip(polys.tolist(),colors):
            page.draw.polygon([tuple(t) for t in poly],tuple(color))

def normal_step(name,before,after):
    values=[]
    for a,b,(_,tri,_) in zip(before,after,mesh(name)):
        _,n,_=face_data(a,tri)
        values.append(np.einsum('ij,ij->i',n,(b-a)[tri].mean(1)))
    return values

def raw_response(name,q,grad):
    # Unconstrained coefficient covector converted using 1 mm / 0.1 rad
    # scaling. Directional difference is of the chart only, no trajectory.
    step=1.e-4
    v=parts(grad*np.r_[np.ones(986),[.01]*3])
    a=shape(name,{k:q[k]-step*v[k] for k in q})
    b=shape(name,{k:q[k]+step*v[k] for k in q})
    return [u/(2*step) for u in normal_step(name,a,b)]

def section(page,name,q,cx,cy,axis,value,compare=False):
    w,h=(50,15.7) if axis=='z' else (17.5,15.7)
    nx,ny=[round(a*page.s*PIXELS) for a in [w,h]]
    ox=23.15 if axis=='z' else 0
    u,v=np.meshgrid((np.arange(nx)-nx/2+.5)/(page.s*PIXELS)+ox,
                    (ny/2-np.arange(ny)-.5)/(page.s*PIXELS)+6.5)
    fields=[u,v,u*0+value]
    if axis=='x':fields=fields[::-1]
    p=np.stack(fields,2).reshape(-1,3)
    indices=labels(p,SEEDS[name],q).reshape(ny,nx)
    a=np.array([rgb(c) for c in PALETTE],dtype='u1')[indices]
    edge=(((indices!=np.roll(indices,1,0))|(indices!=np.roll(indices,1,1)))&(indices!=5))
    a[edge]=rgb(INK)
    if compare:
        from scipy.ndimage import maximum_filter
        def outline(t):
            f=t.copy()
            f[f==5]=0
            return (f!=np.roll(f,1,0))|(f!=np.roll(f,1,1))
        initial=labels(p,SEEDS[name],zero(SEEDS[name])).reshape(ny,nx)
        a[:]=255
        a[maximum_filter(outline(initial),5)]=rgb(INK)
        a[maximum_filter(outline(indices),2)]=rgb(POS)
    page.image.paste(Image.fromarray(a),(round(cx*page.s-nx/2),round(cy*page.s-ny/2)))

def contours(name,q):
    # Corresponding design meridians. Exact side section is rendered
    # separately from the enlarged chart. Port endpoints follow the bay.
    g=SEEDS[name]
    x=rows(g)[:,0]
    xs=np.concatenate([lin(a,b,.20)[:-1] for a,b in zip(x,x[1:])]+[x[-1:]])
    def surface(t):
        return skin(g,np.c_[xs,xs*0+t,xs*0],q['body'])
    def close(p):return np.vstack([p,p[0]])
    bound=close(np.vstack([surface(-1),surface(1)[::-1]]))
    curves=[bound]
    s=np.linspace(0,1,75)
    for i,key in enumerate(('plus','minus')):
        z=0*s
        ref=np.vstack([np.c_[s,z-1,z],np.c_[s[::-1],z+1,z]])
        curves.append(close(component_xyz(g,i,q[key],ref)))
    corners=np.array([[-9,-3.25,0],[9,-3.25,0],[9,3.25,0],[-9,3.25,0]])
    c,Q,_=bay(g,q['pose'])
    curves.append(close(corners@Q.T+c))
    return curves

def overlay(page,name,q,cx,cy,ratio=4):
    s=contours(name,zero(SEEDS[name]))
    t=contours(name,q)
    def xy(p):
        return (p[:,:2]-[23.15,6.5])*[PIXELS,-PIXELS]+[cx,cy]
    for a,b in zip(s,t):
        page.line(xy(a),INK,2.5)
        page.line(xy(a+ratio*(b-a)),POS,1.4)

def legend(page,x,y,entries):
    for color,k in entries:
        page.box(x,y-6,13,13,color,3)
        page.text(x+21,y,k,16,INK)
        x+=32+page.draw.textlength(k,font=font(16*page.s,False))/page.s+14

def ramp(page,x,y,left,right):
    p=np.linspace(-1,1,150)
    for i,c in enumerate(heat(p).astype('u1').tolist()):page.box(x+i,y,1,9,tuple(c))
    page.text(x,y+23,left,14,MUTE)
    page.text(x+150,y+23,right,14,MUTE,False,'rm')
