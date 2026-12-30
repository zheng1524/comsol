"""Vector plates. True 3D tetrahedral zero sets from 017E with orthographic depth culling."""
from base18 import *
import ast,itertools,math
from itertools import product,permutations
from scipy import ndimage as nd
from scipy.spatial import ConvexHull
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import colors as mc
from matplotlib.patches import Polygon,PathPatch,Rectangle
from matplotlib.lines import Line2D
from numba import njit
m=sh
# Run only these geometry definitions, without the production script's I/O or solver imports.
def render_defs():
    src=AE/'shape_e.py'
    tree=ast.parse(src.read_text(encoding='utf8'))
    keep=[f for f in tree.body if isinstance(f,ast.FunctionDef) and f.name in ('surface','raster')]
    assert len(keep)==2
    exec(compile(ast.Module(body=keep,type_ignores=[]),str(src),'exec'),globals())
render_defs()
INK='#142c41';NOTE='#50677a';GRID='#d2dfe5';TEAL='#007d73';BLUE='#205abb';RED='#c55227';PUR='#8251a7'
COL=dict(O='#5e7183',A=BLUE,F=RED,P='#219b94',Q='#006e62')
BODY=['#98b9c7','#11776f','#e79a36']
CM=mc.LinearSegmentedColormap.from_list('delta',['#183e87','#487cbf','#9abcde','#eef1f1','#f6b996','#dc602e','#9e2619'])
mpl.rcParams.update({'font.family':'sans-serif','font.sans-serif':['Microsoft YaHei','Noto Sans CJK SC','DejaVu Sans'],
    'axes.unicode_minus':False,'font.size':10,'axes.spines.top':False,'axes.spines.right':False,
    'axes.spines.left':False,'axes.edgecolor':GRID,'axes.labelcolor':NOTE,'xtick.color':NOTE,
    'ytick.color':NOTE,'text.color':INK,'ytick.major.size':0,'xtick.major.size':0,
    'svg.fonttype':'none','svg.hashsalt':'mag018','pdf.fonttype':42,'axes.titlecolor':INK,
    'path.simplify_threshold':.15,'savefig.facecolor':'white','figure.dpi':108})
def label(f,x,y,t,size=11,c=INK,b=0,ha='left'):
    return f.text(x,y,t,fontsize=size,ha=ha,va='center',weight='bold' if b else 'normal',color=c)
def rule(f,y,start=.042,end=.958,c=GRID):
    f.add_artist(Line2D([start,end],[y,y],transform=f.transFigure,lw=.9,color=c))
def plate(name,sub,i,unit='019 系列'):
    f=plt.figure(figsize=(13.6,8.4))
    label(f,.042,.944,name,22,INK,1)
    label(f,.958,.944,f'{unit}    /    {i:02}',12,TEAL,1,'right')
    label(f,.042,.89,sub,11,NOTE)
    rule(f,.856)
    return f
def foot(f,t,tag='MAG-013 / 014    ·    自研仿真'):
    rule(f,.083);label(f,.042,.043,t,9.6,NOTE); label(f,.958,.043,tag,9.7,TEAL,1,'right')
def export(f,stem):
    for ext in ('png','svg','pdf'):
        f.savefig(PIC/(stem+'.'+ext),dpi=300,metadata={'Creator':'MAG-018'})
    plt.close(f)
def angle(bot=False):
    v=np.array([.34,-.80 if bot else .56,1.])
    v/=np.linalg.norm(v)
    x=np.array([1.,0,0]);x-=v*(v@x);x/=np.linalg.norm(x)
    return np.stack([x,np.cross(v,x),v],axis=1)
CENTER=np.array([62.,8.,0])
def project(points,bot=False):
    return (points-CENTER)@angle(bot)
def block(ax,Q):
    for i,(c,clr) in enumerate(zip(Q,['#8e66ab','#2f5e8a'])):
        c=np.array(c)
        if i:
            ring=np.array([[-9,-6.5],[9,-6.5],[9,6.5],[-9,6.5]])
            h=2.
        else:
            u=np.linspace(0,2*np.pi,65)[:-1];ring=np.array([5*np.cos(u),5*np.sin(u)]).T;h=1.25
        pts=np.column_stack((ring[:,0],np.full(len(ring),h),ring[:,1]))
        a=project(pts+c);b=project(pts*[1,-1,1]+c)
        dark=np.array(mc.to_rgb(clr))*.67
        for j in range(len(ring)):
            k=(j+1)%len(ring)
            if np.cross(np.r_[ring[k]-ring[j],0],np.r_[-angle()[[0,2],2],0])[2]<0:continue
            face=np.stack([a[j],a[k],b[k],b[j]])
            col=dark*(.86+.38*np.sin(np.pi*j/len(ring)))
            ax.fill(face[:,0],face[:,1],fc=col,ec=col,lw=.35)
        ax.fill(a[:,0],a[:,1],color=clr,ec=dark,lw=.56)
def surf(ax,tri,c,bot=False,values=None,limit=1):
    # Output bands are vector polygons, with no bitmap embedded in SVG/PDF.
    d=9
    t=project(tri,bot)
    lo=t[:,:,:2].min((0,1))-1.;hi=t[:,:,:2].max((0,1))+1.
    w,h=np.ceil((hi-lo)*d).astype(int)
    z=(t-np.r_[lo,0])*d
    data,mask=raster(np.ascontiguousarray(z),np.zeros(len(t)) if values is None else values,w,h)
    xx=np.arange(w)/d+lo[0];yy=np.arange(h)/d+lo[1]
    mask=nd.binary_fill_holes(mask)
    shad=nd.gaussian_filter(mask*1.,.68)
    num=nd.gaussian_filter(data[:,:,1 if values is None else 0],.68)
    val=num/shad.clip(.00001)
    outline=mc.to_rgb(c)
    if values is None:
        color=np.array(outline);bright=.45 if c==BODY[0] else .16
        shade=np.array([np.clip((1-bright)*color*(.69+s*.47)+bright+.065*s**4,0,1) for s in np.linspace(0,1,19)])
        lev=np.linspace(-.1,1.1,20);edge=color*.74
    else:
        shade=CM(np.linspace(0,1,27))[:,:3]
        val=(np.arcsinh(val*5/limit)/np.arcsinh(5)).clip(-1,1)
        lev=np.linspace(-1.01,1.01,28);edge=NOTE
    col=ax.contourf(xx,yy,np.ma.array(val,mask=shad<.49),levels=lev,colors=shade,corner_mask=True,antialiased=False)
    col.set_edgecolor('face');col.set_linewidth(.17)
    ax.contour(xx,yy,shad,levels=[.5],colors=[edge],linewidths=.65)
def robot(ax,fields,pose,parts=(0,1,2),change=None,limit=1.,bot=False):
    ax.set_axis_off();ax.set_aspect('equal')
    for i in parts:
        t=surface(fields[i])
        vals=None if change is None else sh.surface_displacement(fields[i],change[i],t.mean(1))*1000
        surf(ax,t,BODY[i],bot,vals,limit)
    if pose is not None:block(ax,pose['Q'])
    ax.set_xlim(-40,40);ax.set_ylim(-15,16)
def key(f,x,y,w,lim):
    ax=f.add_axes([x,y,w,.012]);ax.set_axis_off()
    for i in range(51):ax.add_patch(Rectangle((i/51,0),1.01/51,1,fc=CM(i/50),lw=0))
    for s in [-lim,0,lim]:
        label(f,x+w*(.5+.5*s/lim),y-.017,f'{s:+d}' if s else '0',8.7,NOTE,0,'center')
def decorate(ax):
    ax.set_axisbelow(True);ax.grid(axis='y',color=GRID,lw=.7);ax.tick_params(pad=5)
