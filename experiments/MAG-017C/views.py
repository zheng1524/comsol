"""Measure all pictures on the as-built zero sets and registered Q1 mesh."""
from update import *
from scipy.spatial import ConvexHull
from scipy.ndimage import distance_transform_edt
from PIL import Image,ImageDraw,ImageFont
from functools import lru_cache
import contourpy
import matplotlib as mpl
mpl.use('Agg')
from matplotlib import pyplot as plt,font_manager as fm
from matplotlib.colors import LinearSegmentedColormap
PALETTE=LinearSegmentedColormap.from_list('signed',['#135b9c','#70b4db','#edefea','#f4a366','#bd331c'])
FIG=ROOT/'figures'
FIG.mkdir(exist_ok=True)
NAMES={'B':'B05   六圈联合更新'}
def verdict(row):
    if row['parent'] is None:return '亲本'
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
    text(d,26,36,NAMES[tag]+'    /    实际制造构型与充磁角',30,'white',True)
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
        ds=('未取得 8T 结果' if False else '待测') if not u else f"S6  {u['S6']:.4f} mm"+('' if u['ok'] else '  未通过')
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
                color=tint(val,.025)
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
    text(d,28,y,'外壳与芯的颜色表示亲本表面到提案表面的有符号位移，色阶在 ±25 μm 饱和。',18,NOTE)
    text(d,1030,y,'收缩   −25',17,'#165f9f',True,'rm')
    ramp=Image.fromarray(np.tile(tint(np.linspace(-1,1,351),1).astype('uint8')[None,:,:],(16,1,1)))
    im.paste(ramp,(1048,y-8))
    text(d,1415,y,'+25 μm   生长',17,'#bd331c',True)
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


def design_figure():
    d=read(result_path('B2')) if result_path('B2').exists() else None
    base=d['baseline'] if d else 'F2A'
    if not (AUD/(base+'.json')).exists():return
    rows=[dict(name='B1',parent=None,validation=base)]
    if d and audit(d['validation'])['valid']:
        rows.append(dict(name='B2',parent='B1',validation=d['validation'],accepted=d['accepted']))
    dest=FIG/('B1_B2.png' if d else 'B1.png')
    if not dest.exists():
        im=surfaces_view(rows,'B')
        if not d:
            im=im.crop((0,0,im.width,im.height-76))
            ImageDraw.Draw(im).rectangle((0,im.height-4,im.width,im.height),fill=INK)
        im.save(dest)
def compare_figure(entries):
    if not entries:return
    im=Image.new('RGB',(1650,250+len(entries)*78),'white')
    d=ImageDraw.Draw(im)
    d.rectangle([0,0,1650,84],fill=INK)
    text(d,34,43,'B05   /   同一 B1 的本机正算测速',31,'white',True)
    text(d,1610,43,'从静止算至 8T   ·   含编译、等待与验收',20,'#d2e5eb',False,'rm')
    text(d,40,129,'每路核数 × 路数',20,NOTE,True)
    text(d,300,129,'整批耗时中位数（分钟，越短越好）',21,INK,True)
    text(d,975,129,'有效吞吐量（次/小时，越高越好）',21,INK,True)
    tmax=max(e['seconds'] for e in entries);vmax=max(.01,max(e['rate'] for e in entries))
    for j,e in enumerate(entries):
        y=194+78*j
        text(d,40,y,e['config'],24,INK,True)
        text(d,158,y,'初测' if e['n']==1 else str(e['n'])+' 批',17,NOTE)
        for x,value,span,color,title in [(300,e['seconds'],tmax,'#406c93',f"{e['seconds']/60:.2f}"),
                                          (975,e['rate'],vmax,TEAL,f"{e['rate']:.2f}")]:
            d.rounded_rectangle([x,y-15,x+465,y+15],5,fill='#ecf1f6')
            w=465*value/span
            if w>2:d.rounded_rectangle([x,y-15,x+w,y+15],5,fill=color)
            text(d,x+484,y,title,23,color,True)
    text(d,36,im.height-40,'每组吞吐量按合格次数除以合并墙钟时间计算，失败和等待也计时。基准与候选分开统计。',19,NOTE)
    im.save(FIG/'speed.png')
if __name__=='__main__':design_figure()
