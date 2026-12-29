"""Orthographic views of undeformed, piecewise-linear 017E designs. Lengths in mm."""
from paths_e import *
from basis_e import m,surface_displacement
from design_e import compare_fields
from itertools import permutations,product
from numba import njit
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap,to_rgb
from scipy.ndimage import binary_erosion
from scipy.spatial import ConvexHull

INK='#163146';GREEN='#007b73';RED='#c74420';BLUE='#2868ae';GREY='#526e80';GOLD='#d99629'
C=['#658a98','#168e81','#dba040']
CMAP=LinearSegmentedColormap.from_list('normal',[(0.,'#174073'),(.24,'#427fcd'),(.46,'#bbcde3'),(.5,'#edf2f2'),(.54,'#f7cdb2'),(.77,'#da5523'),(1.,'#92270f')])
def style():
    plt.rcParams.update({'font.family':'sans-serif','font.sans-serif':['Microsoft YaHei','Noto Sans CJK SC','DejaVu Sans'],
        'axes.unicode_minus':False,'font.size':10,'axes.titleweight':'bold','axes.titlepad':9,'axes.labelcolor':INK,
        'axes.spines.right':False,'axes.spines.top':False,'axes.spines.left':False,'axes.edgecolor':'#bdcdd7',
        'xtick.color':GREY,'ytick.color':GREY,'text.color':INK,'axes.titlecolor':INK,'axes.grid':False,'savefig.facecolor':'white'})
def surface(f):
    # Match the six tetrahedra of m.simplex, including 2/2 intersections.
    bits=np.array(list(product((0,1),repeat=3)))
    mask=(f>0)
    cnt=sum(mask[tuple(slice(i,i+n-1) for i,n in zip(k,f.shape))].astype('i1') for k in bits)
    start=np.column_stack(np.nonzero((cnt>0)&(cnt<8)))
    facets=[]
    for order in permutations(np.eye(3,dtype=int)):
        nodes=start[:,None,:]+np.vstack([np.zeros(3,int),np.cumsum(order,0)])[None,:,:]
        values=f[tuple(nodes.transpose(2,0,1))]
        code=(values>0)@np.array([1,2,4,8])
        for k in range(1,15):
            sel=code==k
            if not sel.any():continue
            p=nodes[sel];v=values[sel]
            def pt(i,j):return p[:,i]+(v[:,i]/(v[:,i]-v[:,j]))[:,None]*(p[:,j]-p[:,i])
            a=[i for i in range(4) if (1<<i)&k];b=[i for i in range(4) if i not in a]
            if len(a)>len(b):a,b=b,a
            tri=[pt(i,j) for i in a for j in b]
            facets.append(np.stack(tri[:3],axis=1))
            if len(a)==2:facets.append(np.stack(tri[1:],axis=1))
    out=np.concatenate(facets)*m.H+m.LO
    return out
def view(sign):
    z=np.array([.42,.63,1.])*sign;z/=np.linalg.norm(z)
    x=np.array([1.,0.,0.]);x-=z*(x@z);x/=np.linalg.norm(x)
    y=np.cross(z,x)*sign
    return np.column_stack((x,y,z))
@njit(cache=True)
def raster(q,val,width,height):
    depth=np.full((height,width),-1.e7)
    pix=np.zeros((height,width,2))
    for i in range(len(q)):
        a,b,c=q[i,0],q[i,1],q[i,2]
        u=b-a;v=c-a;d=u[0]*v[1]-u[1]*v[0]
        if abs(d)<1.e-8:continue
        ni=(u[1]*v[2]-u[2]*v[1])*.38+(u[2]*v[0]-u[0]*v[2])*.5+d*.78
        ni=abs(ni)/(np.sqrt((u[1]*v[2]-u[2]*v[1])**2+(u[2]*v[0]-u[0]*v[2])**2+d*d))
        for j in range(max(0,int(min(a[1],b[1],c[1]))),min(int(max(a[1],b[1],c[1]))+1,height)):
            for k in range(max(0,int(min(a[0],b[0],c[0]))),min(int(max(a[0],b[0],c[0]))+1,width)):
                e=((k-a[0])*v[1]-(j-a[1])*v[0])/d
                h=((j-a[1])*u[0]-(k-a[0])*u[1])/d
                if e< -1.e-7 or h< -1.e-7 or e+h>1.0000001:continue
                z=a[2]+e*u[2]+h*v[2]
                if z>depth[j,k]:
                    depth[j,k]=z;pix[j,k,0]=val[i];pix[j,k,1]=ni
    return pix,depth>-1.e6
def render(surfaces,sign,extent,values=None,kmax=None,base=0):
    x,X,y,Y=extent
    A=view(sign)
    density=15
    w,h=[round(density*t) for t in [X-x,Y-y]]
    out=np.ones((h,w,3));silhouettes=[]
    for i,f in enumerate(surfaces):
        s=np.ascontiguousarray((f@A-[x,y,0])*density)
        vals=np.zeros(len(s)) if values is None else values[i]
        b,mask=raster(s,vals,w,h)
        light=b[mask,1][:,None]
        if values is None:
            col=to_rgb(C[i+base])*(.70+.30*light)
            if i+base==0:col=.74+.26*col
        else:
            col=CMAP(.5+.5*b[mask,0]/kmax)[:,:3]*(.91+.09*light)
        out[mask]=col;silhouettes.append(mask)
    return out,silhouettes
def outline(ax,mask,extent,color,ls='-',lw=.85):
    ax.contour(mask.astype(float),levels=[.5],extent=extent,origin='lower',colors=[color],linewidths=[lw],linestyles=[ls])
def blank(ax):
    ax.set_axis_off();ax.set_aspect('equal')
def arrow(ax,p,a,c,lw=1.75,mult=1):
    u=np.deg2rad(a);r=np.array([np.cos(u),np.sin(u)])*6*mult
    ax.annotate('',xy=p+r,xytext=p-r*.12,arrowprops=dict(arrowstyle='-|>',mutation_scale=11,lw=lw,shrinkA=0,shrinkB=0,color=c))
def geom_bounds(pad,sets):
    a=np.vstack(sets);x,y=a.min(0)[:2]-pad;X,Y=a.max(0)[:2]+pad
    return [x,X,y,Y]
def design_page(first,name,where):
    style();where.mkdir(parents=True,exist_ok=True)
    old,a,_=m.restore(first);new,b,_=m.restore(name)
    changes=compare_fields(a,b)
    prev=[surface(f) for f in a];post=[surface(f) if not np.array_equal(f,h) else t for f,h,t in zip(b,a,prev)]
    values=[]
    for i,t in enumerate(prev):
        values.append(np.zeros(len(t)) if np.array_equal(a[i],b[i]) else 1e3*surface_displacement(a[i],b[i],t.mean(1)))
    gap=np.array(new['angles'])-old['angles']
    fig=plt.figure(figsize=(13,9.2))
    fig.text(.04,.946,f'{first}    →    {name}      /      设计形态与充磁方向',size=18,weight='bold')
    fig.text(.04,.906,'未变形设计   ·   三维正交投影   ·   外壳透视以显示实体芯   ·   几何与角度均为原值，未放大',size=10,color=GREY)
    ext=geom_bounds(1.2,[t.reshape(-1,3)@view(1) for t in (prev[0],post[0])])
    ext[2]-=3.5
    before,orig=render(prev,1,ext)
    after,repl=render(post,1,ext)
    for j,(pic,masks,label) in enumerate([(before,orig,'初形'),(after,repl,'本次形态叠图')]):
        ax=fig.add_axes([.038+j*.482,.62,.446,.222])
        ax.imshow(pic,origin='lower',extent=ext)
        for i,mask in enumerate(masks):
            outline(ax,mask,ext,[GREY,'#045549','#894d03'][i],lw=.85)
            if j:outline(ax,orig[i],ext,'#863149',ls='--',lw=.75)
        ax.set_title(f"{label}    {[first,name][j]}",loc='left',fontsize=11)
        ax.plot([ext[0]+1,ext[0]+11],[ext[2]+.6]*2,lw=2,color=INK)
        ax.text(ext[0]+12,ext[2]+.65,'10 mm',va='center',size=8)
        blank(ax)
    fig.text(.04,.588,'右图红色虚线为旧轮廓。微米级差异在整机尺度上可能重合，下排用颜色显示同一表面的法向位移。',size=9,color=GREY)
    fig.text(.04,.548,'局部收缩与生长',size=12,weight='bold')
    fig.text(.96,.548,'上排从右上方看，下排从相反方向看，保持 X 向右。各列独立色标，单位 μm。',ha='right',size=9,color=GREY)
    widths=[.408,.21,.21];starts=[.04,.485,.746]
    for i,(f,width,start) in enumerate(zip(prev,widths,starts)):
        vmax=max(.001,abs(values[i]).max())
        e=geom_bounds(.5,[f.reshape(-1,3)@view(1)])
        fig.text(start,.512,['外壳','磁芯 1','磁芯 2'][i]+f"     RMS  {1e3*changes[i]['rms']:.3f} μm",size=10,weight='bold')
        for j in range(2):
            im,ma=render([f],1-2*j,e,[values[i]],vmax,base=i)
            ax=fig.add_axes([start,.37-j*.138,width,.131])
            ax.imshow(im,origin='lower',extent=e);blank(ax)
        bx=fig.add_axes([start+.008,.207,width-.018,.010])
        if abs(values[i]).max()<1e-6:
            bx.set_axis_off();fig.text(start+width/2,.188,'几何未变',ha='center',size=9,color=GREY)
        else:
            bx.imshow(np.linspace(0,1,256)[None,:],aspect='auto',cmap=CMAP,extent=[-vmax,vmax,0,1])
            bx.set_yticks([]);bx.set_xticks([-vmax,0.,vmax],[f'−{vmax:.2f}','0',f'+{vmax:.2f}']);bx.tick_params(length=1,labelsize=8)
    fig.text(.04,.130,'两芯磁向  /  XY 平面',weight='bold',size=11)
    fig.text(.04,.093,'从 +X 逆时针计角',size=9,color=GREY)
    fig.text(.04,.057,'灰为初形，彩色为当前',size=9,color=GREY)
    for i in range(2):
        x0=.227+i*.38
        ax=fig.add_axes([x0,.029,.092,.124])
        ax.add_patch(plt.Circle([0,0],6.5,facecolor='#f3f6f7',ec='#dce6ec'))
        ax.axvline(0,color='#c3d3d9',lw=.6);ax.axhline(0,color='#c3d3d9',lw=.6)
        arrow(ax,np.zeros(2),old['angles'][i],GREY,lw=4)
        arrow(ax,np.zeros(2),new['angles'][i],C[i+1]);ax.set(xlim=(-7,7),ylim=(-7,7));blank(ax)
        fig.text(x0+.107,.11,f"磁芯 {i+1}     {old['angles'][i]:+.4f}°  →  {new['angles'][i]:+.4f}°",weight='bold',size=10)
        fig.text(x0+.107,.07,f"角度变化  {gap[i]:+.5f}°",size=10,color=C[i+1])
    fig.savefig(where/(name+'_design.png'),dpi=145);plt.close(fig)
    out=dict(first=first,name=name,changes=changes,initial=old['angles'],final=new['angles'],delta_deg=gap)
    dump(where/(name+'_design.json'),out)
    return out
if __name__=='__main__':
    for n in sys.argv[2:]:design_page(sys.argv[1],n,S/'views'/n[2])
