"""Measure all pictures on the as-built zero sets and registered Q1 mesh."""
from progress import *
from scipy.spatial import ConvexHull
from scipy.ndimage import distance_transform_edt
from PIL import Image,ImageDraw,ImageFont
from functools import lru_cache
import contourpy,imageio_ffmpeg
import matplotlib as mpl
mpl.use('Agg')
from matplotlib import pyplot as plt,font_manager as fm
from matplotlib.colors import LinearSegmentedColormap
PALETTE=LinearSegmentedColormap.from_list('signed',['#135b9c','#70b4db','#edefea','#f4a366','#bd331c'])
FIG=ROOT/'figures'
FIG.mkdir(exist_ok=True)
NAMES={'B':'B05   配对磁向','N':'N17004   共同磁向','R':'R2   修正原向'}
def records(tag):
    a=base_audit(tag)
    seq=route(tag)[2]
    seed=dict(name=tag+'0',parent=None,accepted=bool(a and a['ok']),validation=a['label'] if a else None,reason='initial')
    return [seed]+seq
def verdict(row):
    if row['parent'] is None:return '初形'
    if row.get('numerical'):return '仅诊断'
    return '接受' if row['accepted'] else '拒步'
def detail(row):
    label=row.get('validation')
    return audit(label) if label and (AUD/(label+'.json')).exists() else None

INK='#102e40';NOTE='#446173';TEAL='#00796d';AMBER='#d6901f'
COL=['#bdd6e2','#007c78','#cd5a3c','#273e65','#ecaf3d']
PAPER='#f4f8fa'
@lru_cache(None)
def font(n,b=False):
    return ImageFont.truetype(os.getenv('MAG_FONT_BOLD' if b else 'MAG_FONT','C:/Windows/Fonts/msyh'+('bd' if b else '')+'.ttc'),n)
def text(d,x,y,s,n=18,c=INK,b=False,anchor='lm'):
    d.text((x,y),str(s),font=font(n,b),fill=c,anchor=anchor)
def arrow(d,a,b,c,w=3):
    v=b-a;v=v/max(.0001,np.linalg.norm(v));s=v[::-1]*[-1,1]
    d.line([tuple(a),tuple(b)],fill=c,width=w)
    d.polygon([tuple(b),tuple(b-3*w*v+1.6*w*s),tuple(b-3*w*v-1.6*w*s)],fill=c)
def sections(a,j):
    for i,z in enumerate(AX[3-j]):
        f=np.take(a,i,axis=3-j)
        if f.max()<=0:continue
        for line in contourpy.contour_generator(x=X,y=AX[j],z=f.T).lines(0):
            if len(line)<3:continue
            p=np.empty((len(line),3));p[:,[0,j]]=line;p[:,3-j]=z
            yield p
class Scene:
    def __init__(self,row,still=False):
        self.name=name=row['name']
        self.r=detail(row)
        self.desc=verdict(row)+('  ←  '+row['parent'] if row['parent'] else '')
        self.pos,a,record=restore(name)
        self.geo=record['geometry']
        self.partial=False
        if not still:
            label=row['validation']
            self.y=y=track(label)
            self.roll=np.rad2deg(y['roll']);y['load']=y['ratio']
            y['cop']=y['data'][:,9:10]*1000/np.maximum(y['data'][:,7:8],1.e-12)
        self.g=g=mesh(name)

        ps=[];self.groups=[]
        length=0
        for j in (1,2):
            for part,f in enumerate(a):
                for p in sections(f,j):
                    ps.append(p);self.groups.append((j,part,slice(length,length+len(p))));length+=len(p)
        self.arr=[]
        for f,angle in zip(a[1:],self.pos['angles']):
            idx=np.unravel_index(distance_transform_edt(f>0).argmax(),f.shape)
            p=LO+H*np.array(idx)
            u=np.radians(angle)
            ps.append(p+np.outer([-2.65,2.65],[np.cos(u),np.sin(u),0]))
            self.arr.append(slice(length,length+2));length+=2
        self.pts=np.vstack(ps)
        self.W=transfer(g,self.pts)
        np.testing.assert_allclose(self.W@g['x'],self.pts+offset,atol=1.e-8)
        self.rigid=[]
        for points in surfaces(self.pos):
            self.rigid.append((points,transfer(g,points)))
    def points(self,k=None):
        g=self.g
        x=g['x'] if k is None else g['x']+self.y['nm'][k]*1.e-6
        return self.W@x,[w@x for p,w in self.rigid]
def surfaces_view(rows,tag):
    w=1610;height=244;top=130
    im=Image.new('RGB',(w,top+height*len(rows)+82),'white');d=ImageDraw.Draw(im)
    d.rectangle((0,0,w,72),fill=INK)
    text(d,26,36,NAMES[tag]+'    /    初形与逐轮制造构型',30,'white',True)
    text(d,w-24,36,'等比例   ·   不放大位移   ·   每行与其标明的亲本比较',19,'#d0e3ee',False,'rm')
    text(d,26,103,'实物坐标侧视   /   参考磁向',20,INK,True)
    text(d,575,103,'外壳表面',20,INK,True)
    text(d,1092,103,'磁芯 1 与 2 的表面',20,INK,True)
    cam=side_camera()
    for j,row in enumerate(rows):
        y=top+height*j
        name=row['name'];s=Scene(row,True);a=restore(name)[1];u=detail(row)
        b=restore(row['parent'])[1] if row['parent'] else None
        p=pred(name) if b is not None else None
        d.line((24,y,w-24,y),fill='#d0dfe4',width=2)
        text(d,26,y+24,name+'   '+s.desc,21,INK,True)
        ds=('未取得 8T 结果' if (OUT/'blocked'/(tag+'.json')).exists() else '待测') if not u else f"{u['signal_D_mm']:.4f} mm/周期"+('' if u['ok'] else '  未通过')
        text(d,534,y+24,ds,18,TEAL if u and u['ok'] and not row.get('numerical') else NOTE,True,'rm')
        pts,boxes=s.points()
        def pixel(v):return np.array([26,y+168])+np.asarray(v)[...,:2]*[5.,-5.]
        screen=pixel(pts)
        for viewid,part,sl in s.groups:
            if viewid==1:d.polygon(screen[sl].ravel().tolist(),fill=COL[part])
        for h,obj in enumerate(boxes):
            v=pixel(obj);hull=v[ConvexHull(v).vertices]
            d.polygon(hull.ravel().tolist(),fill=COL[4-h],outline=INK)
        for sl in s.arr:
            c,e=screen[sl];arrow(d,c,e,INK,4);arrow(d,c,e,'white',3)
        d.line((26,y+168,526,y+168),fill='#8ca2ad')
        for tick in range(0,101,20):
            x=26+tick*5;d.line((x,y+168,x,y+173),fill=NOTE)
            text(d,x,y+185,tick,13,NOTE,False,'mm')
        text(d,26,y+217,'芯 1   %+.3f°'%s.pos['angles'][0],18,COL[1],True)
        text(d,217,y+217,'芯 2   %+.3f°'%s.pos['angles'][1],18,COL[2],True)
        text(d,518,y+217,'X / mm',15,NOTE,False,'rm')
        for k in range(3):
            f=b[k] if p else a[k]
            t=view(f,cam);mask,points,light,shape=t
            if p:
                val=surface_displacement(f,a[k],points)
                color=tint(val,.08)
            else:color=np.array([[182,203,214],[12,137,130],[206,96,64]][k])
            picture=paint(t,color)
            x=553 if k==0 else 1072
            im.paste(picture,(x,y+26),Image.fromarray(mask.reshape(shape).astype('uint8')*255))
        if p:
            z=p['parts']
            text(d,578,y+202,f"新增 {z[0]['added_mm3']:.2f} mm³     收缩 {z[0]['lost_mm3']:.2f} mm³",17,NOTE)
            text(d,578,y+225,f"均方根 {z[0]['rms']*1000:.1f} μm    峰值 {z[0]['peak']*1000:.1f} μm",16,NOTE)
            for k in [1,2]:
                text(d,1090,y+179+23*k,f"芯 {k}     +{z[k]['added_mm3']:.2f} / −{z[k]['lost_mm3']:.2f} mm³     峰值 {z[k]['peak']*1000:.1f} μm",17,NOTE)
        else:
            text(d,578,y+213,'初始外壳    ·    斜视图',17,NOTE)
            text(d,1090,y+213,'初始双芯    ·    %.2f / %.2f mm³'%tuple(s.geo['cores']),17,NOTE)
    y=im.height-42
    d.line((24,y-36,w-24,y-36),fill='#d0dfe4')
    text(d,28,y,'外壳与芯的颜色表示亲本表面到提案表面的有符号位移，色阶在 ±80 μm 饱和。',18,NOTE)
    text(d,1030,y,'收缩   −80',17,'#165f9f',True,'rm')
    ramp=Image.fromarray(np.tile(tint(np.linspace(-1,1,351),1).astype('uint8')[None,:,:],(16,1,1)))
    im.paste(ramp,(1048,y-8))
    text(d,1415,y,'+80 μm   生长',17,'#bd331c',True)
    return im
def side_camera():
    eye=np.array([.055,.345,1.]);eye/=np.linalg.norm(eye)
    right=np.cross([0.,1.,0.],eye);right/=np.linalg.norm(right)
    up=np.cross(eye,right);wide=516;high=166
    x=(np.arange(wide)-wide*.5)/5.+np.array([50,9,0])@right
    y=(high*.5-np.arange(high))/5.+np.array([50,9,0])@up
    a,b=np.meshgrid(x,y)
    plane=a.ravel()[:,None]*right+b.ravel()[:,None]*up
    return plane,eye,24.,42.,(high,wide),.20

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

def legend(d,y,still):
    for i,s in enumerate(['外壳','磁芯 1','磁芯 2','PCB','电池']):
        x=30+116*i;d.rounded_rectangle((x,y-8,x+20,y+8),3,fill=COL[i])
        text(d,x+26,y,s,17,NOTE)
    if still:
        text(d,620,y,'白箭头为参考磁向     十字为全质量质心     体积按芯号排列     坐标单位 mm',17,NOTE)
        return
    text(d,620,y,'白箭头随芯体变形     十字为全质量质心     橙色三角为合力作用点投影     坐标单位 mm',17,NOTE)
def render(scenes,k,title,still=False,diagnostic=False):
    W=1664;step=202;top=112;Hh=top+step*len(scenes)+62
    im=Image.new('RGB',(W,Hh),'white');d=ImageDraw.Draw(im)
    d.rectangle((0,0,W,65),fill=INK)
    text(d,28,33,title,24,'white',True)
    if still:
        text(d,W-26,34,'初始装配    /    每件按对应试验的实际磁向',20,'#d7edea',False,'rm')
    else:
        angle=2*np.pi*k/40
        text(d,W-128,33,f'{3*k:03d} ms      {k/40:.2f} T     圆场 {k%40*9:03d}°',21,'white',True,'rm')
        o=np.array([W-66.,32.])
        d.ellipse((*tuple(o-24),*tuple(o+24)),outline='#9fc1cd',width=1)
        arrow(d,o,o+22*np.clip(k/40-2,0,1)*np.array([np.cos(angle),-np.sin(angle)]),'#ffce7b',3)
        d.rectangle((0,63,int(W*((k-80)/80 if diagnostic else k/320)),66),fill='#18b4a3')
    text(d,26,90,'编号   /   指定步长' if diagnostic else '编号   /   接受情况',17,NOTE,True)
    text(d,240,90,'侧视     X – Y',17,NOTE,True);text(d,957,90,'俯视     X – Z',17,NOTE,True)
    text(d,1636,90,'固定地面坐标    ·    无形变放大',16,NOTE,False,'rm')
    scale=5.8 if still else 4.72
    x0=-6 if still else -10
    for i,sc in enumerate(scenes):
        y=top+i*step
        d.rectangle((0,y,W,y+step-2),fill=PAPER if i%2==0 else '#fcfdfd')
        d.line((0,y+step-1,W,y+step-1),fill='#d8e4e9')
        text(d,23,y+25,sc.name,22,INK,True)
        tag=sc.desc
        text(d,23,y+55,tag,17,TEAL,True)
        if k>=len(sc.y['cm']):
            text(d,23,y+90,'数值中断',17,COL[2],True)
            text(d,240,y+87,f"第 {sc.r['failure_step']:,} 步中断    /    仅展示至 {(len(sc.y['cm'])-1)*3} ms 的记录",21,NOTE)
            text(d,240,y+125,"未取得 8T 成绩",18,COL[2])
            continue
        cm=sc.y['cm'][k]
        if still:
            a,b=sc.pos['angles'];p,q=sc.geo['cores']
            labels=[f'芯 1   {a:+.2f}°',f'芯 2   {b:+.2f}°',f'{p:.0f} / {q:.0f} mm³',f"最窄间距  {sc.geo['min_gap']:.2f} mm"]
        else:
            cm0=sc.y['cm'][160 if k>=160 and not diagnostic else 0];u=cm-cm0
            labels=[f'ΔX   {u[0]:+.3f} mm',f'ΔZ   {u[2]:+.3f} mm',f'侧倾  {sc.roll[k]:+.2f}°',f"{'段均' if sc.partial else '承载'}  {sc.y['load'][k]:.2f} 倍重"]
        for j,v in enumerate(labels):text(d,23,y+86+j*28,v,17,[COL[1],COL[2],NOTE,NOTE][j] if still else NOTE)
        p,boxes=sc.points(k)
        for j,left in [(1,230),(2,943)]:
            origin=np.array([left-scale*x0,y+(168 if j==1 else 90)])
            def pix(x):return origin+x[..., [0,j]]*[scale,-scale]
            for x in range(0,131 if not still else 101,20):
                xx=origin[0]+scale*x
                d.line((xx,y+6,xx,y+170),fill='#dfebee')
                text(d,xx,y+184,x,14,'#647d8c',False,'mm')
            d.line((left,origin[1],left+684,origin[1]),fill='#647d8c' if j==1 else '#c0d1da',width=2 if j==1 else 1)
            screen=pix(p)
            if not still and (screen[:,0].min()<left or screen[:,0].max()>left+684 or screen[:,1].min()<y+2 or screen[:,1].max()>y+178):
                d.rounded_rectangle((left+14,y+60,left+640,y+116),6,fill='#f4eee8')
                text(d,left+30,y+88,f'超出固定视野    /    质心 X {cm[0]:+.1f}   Y {cm[1]:+.1f}   Z {cm[2]:+.1f} mm',18,NOTE)
                continue
            for view,part,sl in sc.groups:
                if view==j:d.polygon(screen[sl].ravel().tolist(),fill=COL[part])
            for h,obj in enumerate(boxes):
                v=pix(obj);hull=v[ConvexHull(v).vertices]
                d.polygon(hull.ravel().tolist(),fill=COL[4-h],outline=INK)
            if j==1:
                for sl in sc.arr:
                    u,v=screen[sl];arrow(d,u,v,INK,4);arrow(d,u,v,'white',3)
                if not still and not sc.partial and sc.y['load'][k]>.01:
                    px=origin[0]+scale*sc.y['cop'][k,0];py=origin[1]
                    d.polygon([(px,py-10),(px-6,py+1),(px+6,py+1)],fill='#f18d29',outline='#8f511c')
            xh,yh=pix(cm)
            for width,color in [(5,'white'),(2,INK)]:
                d.line((xh-7,yh,xh+7,yh),fill=color,width=width);d.line((xh,yh-7,xh,yh+7),fill=color,width=width)
    legend(d,Hh-32,still)
    return im
def curves(data,tag):
    fm.fontManager.addfont(font(12).path)
    mpl.rcParams.update({'font.family':fm.FontProperties(fname=font(12).path).get_name(),'axes.unicode_minus':False,
                         'font.size':10,'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#bed0d9',
                         'axes.labelcolor':NOTE,'xtick.color':NOTE,'ytick.color':NOTE,'lines.linewidth':1.7})
    fig,ax=plt.subplots(2,3,figsize=(14,6.6),dpi=135)
    fig.subplots_adjust(left=.065,right=.982,bottom=.09,top=.80,wspace=.30,hspace=.44)
    fig.suptitle(NAMES[tag]+'    /    推进与运动风险',x=.062,y=.965,ha='left',color=INK,weight='bold',size=17)
    for a,title in zip(ax.ravel(),['计分周期推进   /   mm','平均分段推进   /   mm','同相位姿态差   /   mm',
                                  'PCB 侧倾   /   °','相对 4T 横漂   /   mm','法向承载   /   倍重']):
        a.set_title(title,loc='left',color=INK,pad=9,size=11)
        a.grid(True,color='#e2eaee',lw=.65,zorder=0)
    colors=['#455f77','#068474','#d4623b','#6168b3','#ae7e1b']
    for i,row in enumerate(data):
        s=detail(row);m=load(OUT/'evidence'/(row['validation']+'.npz'))
        style=dict(label=row['name']+' '+verdict(row),color=colors[i],ls='-' if i==0 or row['accepted'] else '--')
        ax[0,0].plot(range(5,9),s['cycles'],marker='o',**style)
        ax[0,1].plot([90,180,270,360],s['phases'],marker='o',**style)
        ax[0,2].plot([1,2],[s['phase_gaps'][k]['rms_mm'] for k in ['1T','2T']],marker='o',**style)
        for j,signal in enumerate([np.rad2deg(m['roll']),m['cm'][:,2]-m['cm'][160,2],m['ratio']]):
            ax[1,j].plot(np.arange(160,321)/40,signal[160:],**style)
            ax[1,j].set_xticks(range(4,9),[str(x)+'T' for x in range(4,9)])
    ax[0,0].set_xticks(range(5,9));ax[0,1].set_xticks([90,180,270,360],['0–90°','90–180°','180–270°','270–360°'])
    ax[0,1].axhline(0,color='#9baeb8',lw=1);ax[0,2].set_xticks([1,2],['相距 1T','相距 2T'])
    ax[0,2].set_xlim(.73,2.27);ax[1,2].axhline(.1,color='#a34a20',lw=.7,ls=':')
    fig.legend(*ax[0,0].get_legend_handles_labels(),ncol=5,bbox_to_anchor=(.055,.915),loc='upper left',frameon=False)
    fig.text(.065,.012,'下排为 4T–8T 的真实数值。各图独立纵轴，横漂纵轴单独放大。侧倾合格与否按全程检查。',color=NOTE)
    fig.savefig(FIG/(tag+'_risk.png'));plt.close(fig)

def draw_case(tag,preview=False):
    rows=records(tag)
    guided=[x for x in rows if detail(x)]
    if not preview and not guided:return
    path=LOC if preview else FIG
    picture=surfaces_view(rows,tag)
    picture.save(path/(tag+'_history.png'))
    if preview or not guided:return
    curves(guided,tag)
    scenes=[Scene(row) for row in guided]
    title=NAMES[tag]+'   /   同相位回放    ·    位移以 4T 为起点'
    im=render(scenes,160,title)
    im.save(FIG/(tag+'_phase.png'))
    tmp=LOC/(tag+'_replay.mp4')
    proc=imageio_ffmpeg.write_frames(str(tmp),im.size,fps=15,codec='libx264',quality=8,macro_block_size=2,output_params=['-threads','1','-movflags','+faststart'])
    proc.send(None)
    try:
        for k in range(160,321):proc.send(render(scenes,k,title).tobytes())
    finally:proc.close()
    assert tmp.stat().st_size>8000
    tmp.replace(FIG/tmp.name)
    log('rendered',tag,[s.name for s in scenes])
if __name__=='__main__':
    for tag in 'BN':draw_case(tag,'preview' in sys.argv)
