"""Same-scale projections of sampled material cross sections, displaced with the actual Q1 solution."""
from mapping import *
from PIL import Image,ImageDraw,ImageFont
from scipy.spatial import ConvexHull
from functools import lru_cache
import contourpy
FIG=ROOT/'figures'
FIG.mkdir(exist_ok=True)
INK='#142e44';SLATE='#456275';RED='#c54936';TEAL='#00847e';BLUE='#39689f';GOLD='#cc8217'
NAMES=['外壳','芯 1','芯 2','PCB','电池']
PALETTE=['#c6dce5','#147f80','#ce5748','#3e587a','#e8ae48']
@lru_cache(maxsize=30)
def font(n,b=False):
    return ImageFont.truetype(os.getenv('MAG_FONT_BOLD' if b else 'MAG_FONT','C:/Windows/Fonts/msyh'+('bd' if b else '')+'.ttc'),n)
def projections(a,j):
    # Union of complete 0.5 mm slices; the same reference points are used through time.
    polys=[]
    v=2 if j==1 else 1
    for i,s in enumerate(AX[v]):
        f=np.take(a,i,axis=v)
        if f.max()<=0:continue
        for curve in contourpy.contour_generator(x=X,y=AX[j],z=f.T).lines(0):
            if len(curve)<3:continue
            p=np.empty((len(curve),3));p[:,0]=curve[:,0];p[:,j]=curve[:,1];p[:,v]=s
            polys.append(p)
    return polys
class Scene:
    def __init__(self,name,label=None,raw=False):
        self.name=name;self.label=label
        self.d,a,_=restore(name)
        if raw:
            _,a,_,_=generate(self.d['seed'],self.d['symmetric'])
        self.keys=[];points=[]
        for j in [1,2]:
            for i,u in enumerate(a):
                for p in projections(u,j):
                    points.append(p);self.keys.append((j,i))
        battery,pcb=surfaces(self.d)
        for i,p in [(3,pcb[::7]),(4,battery[::6])]:
            points.append(p);self.keys.append((0,i))
        for i,v in enumerate(a[1:]):
            c=XYZ[(v>0).ravel()].mean(0)
            t=np.deg2rad(self.d['angles'][i])
            direction=np.array([np.cos(t),np.sin(t),0])
            points.append(c+np.outer([-2.85,2.85],direction));self.keys.append((0,5+i))
        v=rotation(self.d)[:,1]
        points.append(self.d['Q'][0]+np.outer([-2.3,2.3],v));self.keys.append((0,7))
        # Mark the PCB's long axis in its actual pose.
        points.append(self.d['Q'][1]+np.array([[-7,0,0],[7,0,0]]));self.keys.append((0,8))
        self.points=np.vstack(points);self.breaks=np.cumsum([len(v) for v in points])[:-1]
        if label:
            self.W=transfer(mesh(name),self.points)
            y=load(OUT/'tracks'/(label+'.npz'))
            self.u=y['nm'];self.cm=y['cm'];self.roll=np.rad2deg(y['roll']);self.support=y['ratio']
    def positions(self,k):
        p=self.points+offset
        if self.label:p=p+self.W@(self.u[k]*1e-6)
        return np.split(p,self.breaks)
def arrow(d,p,q,col,r):
    a=q-p;v=np.linalg.norm(a)
    if v<r*1.8:return
    a/=v;b=a[::-1]*np.array([1,-1])
    d.line([tuple(p),tuple(q)],fill=col,width=max(2,int(.46*r)))
    d.polygon([tuple(q),tuple(q-1.8*r*a+b*r),tuple(q-1.8*r*a-b*r)],fill=col)
def render(scenes,k,title,heading,moving=False):
    W=1240;stride=201;Hh=120+stride*len(scenes)+54
    image=Image.new('RGB',(W,Hh),'white')
    d=ImageDraw.Draw(image)
    d.rectangle((0,0,W,70),fill=INK)
    d.text((23,12),title,font=font(27,True),fill='white')
    if moving:
        d.text((810,17),f'{3*k:03d} ms     {k/40:.2f} T',font=font(21),fill='white')
        a=2*np.pi*k/40
        o=np.array([1177.,34.])
        d.ellipse((*tuple(o-24),*tuple(o+24)),outline='#c0dbe7',width=1)
        arrow(d,o,o+22*np.array([np.cos(a),-np.sin(a)]),'#ffdc74',4)
        d.text((1106,18),'B',font=font(20,True),fill='white')
    d.text((22,80),heading,font=font(16),fill=SLATE)
    d.text((315,81),'侧视    X – Y',font=font(17,True),fill=INK)
    d.text((846,81),'俯视    X – Z',font=font(17,True),fill=INK)
    scale=4.55
    for i,(tag,sc) in enumerate(scenes):
        y=113+i*stride
        d.rectangle((0,y,W,y+stride-4),fill='#f2f7fa' if i%2==0 else '#fafbfc')
        d.text((18,y+18),tag,font=font(19,True),fill=INK)
        d.text((18,y+51),sc.name,font=font(14),fill=SLATE)
        if sc.label:
            start=160 if k>=160 else 0
            d.text((18,y+81),f"ΔX {sc.cm[k,0]-sc.cm[start,0]:+.2f} mm",font=font(15),fill=TEAL)
            d.text((18,y+110),f"侧倾 {sc.roll[k]:+.2f}°",font=font(15),fill=INK)
            d.text((18,y+137),f"支撑 {sc.support[k]:.2f}×",font=font(15),fill=INK)
        else:
            d.text((18,y+84),'磁向  '+', '.join(f'{t:.0f}°' for t in sc.d['angles']),font=font(14),fill=INK)
            d.text((18,y+112),'电池  '+', '.join(f'{t:.1f}°' for t in sc.d['tilt_deg']),font=font(14),fill=INK)
        pp=sc.positions(k)
        for j in [1,2]:
            left=178+(j-1)*533
            xy=np.array([left,y+(164 if j==1 else 98)])
            def pix(p):return xy+(p[:,[0,j]]-[10.,0])*[scale,-scale]
            d.line((left,xy[1],left+513,xy[1]),fill='#718da0' if j==1 else '#c6d2dc',width=2 if j==1 else 1)
            for x in range(20,121,20):
                tx=left+(x-10)*scale
                d.line((tx,y+17,tx,y+171),fill='#e2e9ee',width=1)
                d.text((tx-9,y+172),str(x),font=font(12),fill=SLATE)
            for (kind,part),p in zip(sc.keys,pp):
                if kind and kind!=j:continue
                v=pix(p)
                if part<5:
                    if part in (3,4):v=v[ConvexHull(v).vertices]
                    d.polygon([tuple(a) for a in v],fill=PALETTE[part])
                elif part in (5,6):
                    if j==1:arrow(d,v[0],v[1],'white',4)
                elif part==7:
                    d.line([tuple(q) for q in v],fill=INK,width=2)
                    d.ellipse((*tuple(v[1]-2),*tuple(v[1]+2)),fill=INK)
                else:d.line([tuple(q) for q in v],fill='#c8def2',width=2)
    for i,n in enumerate(NAMES):
        x=20+102*i
        d.rectangle((x,Hh-36,x+17,Hh-19),fill=PALETTE[i])
        d.text((x+23,Hh-41),n,font=font(16),fill=INK)
    d.text((551,Hh-41),'白箭头为磁向    黑线为电池轴投影    原比例 1×    单位 mm',font=font(16),fill=SLATE)
    return image
def screens():
    if all((FIG/v).exists() and (FIG/v).stat().st_mtime>=Path(__file__).stat().st_mtime for v in ['starters.png','repair.png']):return
    a=[('初筛起点',Scene(x.stem)) for x in sorted((OUT/'design').glob('S*.json'))]
    render(a,0,'初筛构型    /    保留左右偏移与斜装电池','几何输入   ·   无动力学').save(FIG/'starters.png')
    main=read(OUT/'selection.json')['selected']
    render([('体积修复前',Scene(main,raw=True)),('修复后',Scene(main))],0,
        '主例装配    /    从原场横移到连续覆胶','原场含未验收的装配').save(FIG/'repair.png')
def replay(pairs,file):
    scenes=[(tag,Scene(name,label)) for tag,name,label in pairs]
    render(scenes,0,'MAG-015    /    初始装配与同尺度对照','COMSOL 输入').save(FIG/(file+'.png'))
    frames=[]
    for k in range(160,321,2):
        img=render(scenes,k,'COMSOL    /    同场相位与真实位移','相对 4T    ·    6 ms / 帧',True)
        frames.append(img.resize((992,round(img.height*.8)),Image.Resampling.LANCZOS).quantize(96,dither=Image.Dither.NONE))
    frames[0].save(FIG/(file+'.gif'),save_all=True,append_images=frames[1:],loop=0,duration=80,optimize=True,disposal=2)
if __name__=='__main__':screens()
