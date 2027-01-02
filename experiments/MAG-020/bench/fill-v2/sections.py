"""Draw working sections from the closed B1/B2P and C1/C2I STL assemblies."""
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.path import Path
from matplotlib.patches import Circle, PathPatch, FancyArrowPatch
import numpy as np

from lids import HERE, k, loaded, GATE, VENTS, B_NAME, C_NAME, STATIONS, core_paths

W, H = 1280, 1490
ink, sub, line = '#102f40', '#425d6f', '#708b9b'
resin, base, seat, aqua = '#d7e4eb', '#b7cbd7', '#f8fbfd', '#71d7c9'
paste, out, vent, entry = '#ffd683', '#af5704', '#087866', '#d04322'
mpl.rcParams.update({'font.family': 'sans-serif',
                     'font.sans-serif': ['Microsoft YaHei', 'Noto Sans CJK SC', 'DejaVu Sans'],
                     'axes.unicode_minus': False})
fig = plt.figure(figsize=(W/72,H/72), dpi=144)
ax = fig.add_axes([0,0,1,1], xlim=(0,W), ylim=(H,0))
ax.set_axis_off()


def label(x,y,t,n=22,c=ink,align='left',bold=False):
    ax.text(x,y,t,fontsize=n,color=c,ha=align,va='center',
            weight='bold' if bold else 'normal', zorder=10)


def stroke(x,y,x2,y2,c=line,lw=1.4):
    ax.plot([x,x2],[y,y2],color=c,linewidth=lw, zorder=6)


def arrow(x,y,x2,y2,c):
    ax.add_patch(FancyArrowPatch((x,y),(x2,y2),arrowstyle='-|>',mutation_scale=20,
                                linewidth=2.8,color=c,shrinkA=0,shrinkB=0,zorder=8))


def draw(section, origin, scale, color, edge=line, view='xy'):
    paths=[]
    for poly in section.to_polygons():
        u,v=np.array(poly).T
        px,py={'xy':(u,-v), 'xz':(u,v), 'yz':(v,u)}[view]
        points = np.column_stack((px,py))*scale + origin
        paths.append(Path(np.vstack((points,points[0])),closed=True))
    ax.add_patch(PathPatch(Path.make_compound_path(*paths),facecolor=color,
                           edgecolor=edge,lw=1.3))


def ports(origin,s,holes,fill,rim):
    for x,y,d in holes:
        ax.add_patch(Circle((origin[0]+x*s,origin[1]-y*s), d*s/2,facecolor=fill,
                            edgecolor=rim,lw=2.2,zorder=5))


def heading(y,t,desc):
    stroke(50,y-36,W-50,y-36,'#bad0d8',1.6)
    label(50,y,t,27,ink,bold=True)
    label(W-50,y,desc,21,sub,'right')


b1 = loaded(k.out/'B1_core_base.stl')
bp = loaded(HERE/(B_NAME+'.stl'))
c1 = loaded(k.out/'C1_sole.stl')
ci = loaded(HERE/(C_NAME+'.stl'))
bcasts = [m for m in (k.block(0,-16,-8,60,16,8)-b1-bp).decompose() if m.volume()>1000]
ccast = max((k.block(0,-20,-5,100,20,13)-c1-ci).decompose(),key=lambda m:m.volume())

label(48,50,'K1 两块替换盖板',38,ink,bold=True)
label(1230,52,'试制图  /  沿用 B1、C1 和 C3',22,sub,'right')
heading(133,'01    B2P  磁芯盖','敞开填料，缓慢合模。侧槽排余料，顶孔排气。')
bo, bs = (50,340), 9.2
draw(bp.slice(7.95),bo,bs,resin)
for m in bcasts:
    draw(m.slice(.2),bo,bs,paste,out)
for (x,slot),title in zip(STATIONS,['后芯','前芯']):
    ports(bo,bs,core_paths(x,slot)[0],'white',vent)
    label(bo[0]+x*bs,340,title,21,ink,'center',True)
    for sign in (-1,1):
        xp=bo[0]+slot*bs
        arrow(xp,340+sign*9*bs,xp,340+sign*18*bs,out)
label(326,528,'俯视两腔  ·  绿圈标出顶部排气孔',20,sub,'center')
rear = min(bcasts,key=lambda p:p.bounding_box()[0])
for obj,col,edge in [(b1,base,line),(bp,resin,line),(rear,paste,out)]:
    cut = obj.rotate((0,-90,0)).slice(STATIONS[0][1])
    draw(cut,(929,340),16.2,col,edge,'yz')
label(929,236,'B2P',21,ink,'center',True)
label(929,444,'B1',21,ink,'center',True)
label(929,340,'磁粉胶',22,'#663608','center',True)
for sign in (-1,1):
    arrow(929+sign*177,332,929+sign*298,332,out)
label(929,528,'沿后芯侧槽剖开  ·  箭头指向余料出口',20,sub,'center')

heading(609,'02    C2I  底胶灌入盖','先合好空模，再从红孔缓慢灌胶。这一步不放零件。')
co, cs = (50,891), 11.8
draw(ci.slice(12.98),co,cs,resin)
draw(ccast.slice(5.995),co,cs,aqua,vent)
draw(ci.slice(5.995),co,cs,seat,sub)
ports(co,cs,VENTS,'white',vent)
ports(co,cs,[GATE],entry,'white')
for x,t in [(21,'后芯'),(40,'PCB'),(56,'电池'),(75,'前芯')]:
    label(50+cs*x,890,t,23,ink,'center',True)
label(50+64*cs,716,'进胶口  Ø4 mm',22,entry,'center',True)
arrow(50+64*cs,740,50+64*cs,861,entry)
for x,tx in [(12.35,291),(86,977)]:
    label(tx,715,'观察出胶',20,vent,'center',True)
    arrow(tx,739,50+x*cs,808,vent)
label(404,1166,'白色区域是盖底的四个定位凸台',20,sub,'center')
label(944,1166,'绿圈标出 9 个排气溢胶孔',20,vent,'center')
for m,col,edge in [(c1,base,line),(ci,resin,line),(ccast,aqua,vent)]:
    draw(m.rotate((90,0,0)).slice(0),(50,1370),11.8,col,edge,'xz')
label(50+40*cs,1270,'C2I',22,ink,'center',True)
label(50+40*cs,1391,'C1',22,ink,'center',True)
arrow(50+64*cs,1190,50+64*cs,1310,entry)
for x in (12.35,86):
    arrow(50+x*cs,1293,50+x*cs,1190,vent)
label(640,1462,'底胶定形后，留在 C1 内。取下 C2I，修平胶柱，放入四件，再换 C3 封装。',21,ink,'center',True)
fig.savefig(HERE/'sections.png',dpi=144)
plt.close(fig)
