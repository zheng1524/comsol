"""Same-camera views of true tetrahedral zero sets, signed probes, and repaired displacement."""
from update import *
import matplotlib as mpl
mpl.use('Agg')
from matplotlib import pyplot as plt,font_manager as fm
from matplotlib.colors import LinearSegmentedColormap
from PIL import Image,ImageDraw,ImageFont
FIG=ROOT/'figures'
FIG.mkdir(exist_ok=True)
FONT=Path(os.environ.get('MAG016_FONT','C:/Windows/Fonts/msyh.ttc'))
BOLD=FONT.with_name('msyhbd.ttc')
INK='#192f41';SLATE='#486172';DARK='#14675d'
RED='#c94930';BLUE='#176194';LINE='#d6e0e2'
PALETTE=LinearSegmentedColormap.from_list('signed',['#15578e','#70afd5','#f0f2ea','#f3a061','#b93326'])
NAMES=['硅胶外壳','磁芯 1','磁芯 2']
def font(n,heavy=False):return ImageFont.truetype(str(BOLD if heavy and BOLD.exists() else FONT),n)
def label(draw,loc,text,size=24,fill=INK,bold=False,anchor='lm'):
    draw.text(loc,text,fill=fill,font=font(size,bold),anchor=anchor)

def camera(f,k):
    p=edge(f)
    eye=np.array([.15,.44,1.]);eye/=np.linalg.norm(eye)
    right=np.cross([0.,1.,0.],eye);right/=np.linalg.norm(right)
    up=np.cross(eye,right)
    span=np.column_stack([p@right,p@up])
    a=span.min(0);b=span.max(0)
    wide=700;high=[239,379,272][k]
    unit=max((b[0]-a[0])/(wide-44),(b[1]-a[1])/(high-26))
    x=np.arange(wide)-wide*.5;y=high*.5-np.arange(high)
    s,t=np.meshgrid(x*unit+(a[0]+b[0])/2,y*unit+(a[1]+b[1])/2)
    xx=(s.ravel()[:,None]*right+t.ravel()[:,None]*up)
    origin=(p@eye).max()+1
    return xx,eye,origin,origin-(p@eye).min()+2,(high,wide),unit

@njit(cache=True)
def point(f,x,y,z):
    a=(x+1.)/H;b=(y+1.)/H;c=(z+13.)/H
    if a<0 or b<0 or c<0 or a>=SH[0]-1 or b>=SH[1]-1 or c>=SH[2]-1:return -10.
    i,j,k=int(a),int(b),int(c)
    a-=i;b-=j;c-=k
    u,v,s=SH[1]*SH[2],SH[2],1
    idx=i*u+j*v+k
    if a<b:a,b=b,a;u,v=v,u
    if a<c:a,c=c,a;u,s=s,u
    if b<c:b,c=c,b;v,s=s,v
    return (1-a)*f[idx]+(a-b)*f[idx+u]+(b-c)*f[idx+u+v]+c*f[idx+u+v+s]
@njit(cache=True)
def march(f,p,v,start,length):
    res=np.zeros_like(p)
    mask=np.zeros(len(p),np.bool_)
    for i in range(len(p)):
        x,y,z=p[i]
        for t in range(int(length/.20)+1):
            d=start-.2*t
            if point(f,x+v[0]*d,y+v[1]*d,z+v[2]*d)>0:
                lo=d;hi=d+.2
                for j in range(17):
                    mid=(hi+lo)/2
                    if point(f,x+v[0]*mid,y+v[1]*mid,z+v[2]*mid)>0:lo=mid
                    else:hi=mid
                for j in range(3):res[i,j]=p[i,j]+lo*v[j]
                mask[i]=True
                break
    return res[mask],mask

def view(f,cam):
    p,mask=march(f.ravel(),*cam[:4])
    iw=simplex(p)
    n=-np.column_stack([interp(u,iw=iw) for u in np.gradient(f,H)])
    n/=np.maximum(np.linalg.norm(n,axis=1,keepdims=True),1.e-12)
    spec=np.clip(n@np.array([-.24,.70,.67]),0,1)
    edge_light=(1-np.clip(n@cam[1],0,1))**3
    light=.76+.28*spec-.13*edge_light+.05*spec**20
    return mask,p,light,cam[-2]

def paint(t,rgb):
    mask,p,light,shape=t
    vals=np.full((mask.size,3),255,np.uint8)
    vals[mask]=(np.asarray(rgb)*light[:,None]).clip(0,255).astype(np.uint8)
    return Image.fromarray(vals.reshape(*shape,3))

def tint(x,m):
    return PALETTE(np.clip((x/m+1)/2,0.,1.))[:,:3]*255

def bar(image,draw,x,y,value,unit):
    a=np.arange(380)/379
    strip=(PALETTE(a)[:,:3]*255).astype(np.uint8)
    image.paste(Image.fromarray(np.repeat(strip[None],13,0)),(x+161,y))
    label(draw,(x+151,y+6),'−'+value,19,BLUE,False,'rm')
    label(draw,(x+551,y+6),'+'+value,19,RED)
    label(draw,(x+351,y+30),unit,17,SLATE,False,'mm')
    draw.line((x+351,y-3,x+351,y+15),INK,1)

def surfaces_chart(proof):
    d,a,_=restore('S00')
    size=2230,1660
    image=Image.new('RGB',size,'white');g=ImageDraw.Draw(image)
    label(g,(58,55),'S00     /     从局部灵敏度到真实表面变化',45,INK,True)
    label(g,(2170,56),'MAG–016     •     COMSOL    /    ΔX (4T → 8T) ÷ 4',24,DARK,True,'rm')
    label(g,(60,110),'三列共用视角和行内尺度，向右为 +X，视线来自 +Z 上方。每个部件单独显示，色阶按行标注。',25,SLATE)
    for i,text in enumerate(['01    初始构型','02    伴随局部灵敏度','03    正向改形后的增减']):
        x=42+i*721
        g.rounded_rectangle((x,156,x+697,219),radius=9,fill='#edf3f4')
        label(g,(x+25,188),text,29,INK,True)
    y=236
    for k,f in enumerate(a):
        row=next(p for p in proof['pairs'] if k in p['indices'])
        _,q,_=restore(row['arms'][0]['name'])
        cam=camera(f,k);co=view(f,cam);moved=view(q[k],cam)
        m=load(OUT/'surface'/('part%d.npz'%k))
        sens=interp(m['local'],co[1])
        # Physical signed distance of the repaired surface to the parent, sampled on the new surface.
        delta=-surface_displacement(q[k],f,moved[1])*1.e3
        hi=max(abs(m['score']).max(),abs(sens).max(),1e-13)
        hd=max(abs(delta).max(),1e-6)
        y0=y+47
        for j,im in enumerate([paint(co,[(149,200,199),(224,163,93),(141,156,207)][k]),paint(co,tint(sens,hi)),paint(moved,tint(delta,hd))]):
            image.paste(im,(42+721*j,y0))
        label(g,(62,y+24),NAMES[k],26,DARK,True)
        label(g,(721,y+24),'X = %.1f 至 %.1f mm'%(m['points'][:,0].min(),m['points'][:,0].max()),21,SLATE,False,'rm')
        y=y0+cam[-2][0]+17
        width=10 if k==0 else 5
        g.line((73,y+8,73+width/cam[-1],y+8),INK,5)
        label(g,(86+width/cam[-1],y+8),str(width)+' mm',20,SLATE)
        label(g,(722,y+8),'实际 RMS  %.1f μm'%(row['arms'][0]['parts'][str(k)]['rms']*1e3),21,SLATE,False,'rm')
        bar(image,g,763,y,'%.3g'%hi,'mm/周期  每 mm 局部法向控制量')
        bar(image,g,1484,y,'%.2f'%hd,'μm   修复后位移')
        y+=64;g.line((45,y,2180,y),LINE,2);y+=5
    label(g,(61,y+33),'蓝色表示负灵敏度或收缩，红色表示正灵敏度或生长。中列含体积补偿，右列已去旧方向并修复，几何按原尺寸显示。',23,SLATE)
    image.crop((0,0,size[0],y+69)).save(FIG/'surfaces.png',optimize=True)

def motion(rows):
    fm.fontManager.addfont(str(FONT))
    mpl.rcParams.update({'font.family':fm.FontProperties(fname=str(FONT)).get_name(),'font.size':11,'axes.spines.top':False,'axes.spines.right':False,
        'axes.unicode_minus':False,'axes.titlecolor':INK,'axes.edgecolor':LINE,'axes.labelcolor':SLATE,'xtick.color':SLATE,'ytick.color':SLATE,
        'legend.frameon':False,'text.color':INK})
    fig,axes=plt.subplots(2,2,figsize=(13,6.9),layout='constrained')
    colors=[INK,RED,BLUE,'#0e846b','#9572b9']
    for i,(tag,label) in enumerate(rows):
        b=track(tag);t=b['data'][:,0]/.12;cm=b['cm']
        for j,(ax,arr) in enumerate(zip(axes.flat,(cm[:,0]-cm[0,0],b['ratio'],cm[:,2]-cm[160,2],np.rad2deg(b['roll'])))):
            ax.plot(t,arr,color=colors[i],lw=1.8 if i==0 else 1.2,ls='--' if i in (2,4) else '-',label=label)
    for j,(ax,title) in enumerate(zip(axes.flat,('从静止开始的前进位移  (mm)','地面支撑 / 自重','相对 4T 的横漂  (mm)','PCB 侧倾角  (°)'))):
        ax.set_title(title,loc='left',fontsize=13,pad=9)
        ax.grid(axis='y',color='#e4eced')
        ax.set(xlim=(0,8) if j<2 else (4,8),xlabel='时间  (T)')
        if j<2:ax.axvspan(0,4,color='#ecf2f5',zorder=-1)
    axes[0,0].legend(fontsize=9.5,ncol=2,loc='upper left')
    axes[0,1].axhline(1,ls=':',color=SLATE,lw=1)
    fig.suptitle('S00   /   真实运动与承载      采样间隔 3 ms，计分区间 4T 至 8T',fontsize=16,x=.02,ha='left')
    fig.savefig(FIG/'motion.png',dpi=145);plt.close(fig)
