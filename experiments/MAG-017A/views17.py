"""Same-scale measured views. 3-D reference contours transported by Q1, inserts by rigid pose."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent/'preserved'))
from bind17 import *
from tools.edge17 import expanded
from measure import transfer
from scipy.spatial import ConvexHull
from scipy.ndimage import distance_transform_edt
from PIL import Image,ImageDraw,ImageFont
from functools import lru_cache
import contourpy,imageio_ffmpeg
FIG=ROOT.parent/'figures'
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
    def __init__(self,rid):
        self.rid=rid
        row=next(q for q in rows()+expanded() if q['run_id']==rid)
        self.name=row['id']+(' · q'+rid[-1] if '_q' in rid else '');self.mode=row['mode']
        self.pos,a,rec,centers=inputs(row)
        self.geo=rec['geometry']
        self.partial=not (OUT/'tracks'/(rid+'.npz')).exists()
        self.y=y=load(OUT/('partial' if self.partial else 'tracks')/(rid+'.npz'))
        self.r=read(OUT/'results'/(rid+'.json'))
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
        self.W=transfer(np.array(CFG['nominal']),y['ids'],self.pts)
        np.testing.assert_allclose(self.W@y['x0'],self.pts+[0,CFG['floor_offset_mm'],0],atol=1.e-8)
        theta=np.arange(128)*np.pi/64
        battery=np.vstack([np.c_[5*np.cos(theta),np.full(128,h),5*np.sin(theta)] for h in (-1.25,1.25)])
        self.rigid=[battery,grid([[-9.,9.],[-2.,2.],[-6.5,6.5]])]
        self.roll=np.rad2deg(np.unwrap(np.arctan2(y['R'][:,1,5,1],y['R'][:,1,4,1])))
    def points(self,k):
        y=self.y
        p=self.W@(y['x0']+y['nm'][k]*1e-6)
        boxes=[shape@R[3:].T+R[0] for R,shape in zip(y['R'][k],self.rigid)]
        return p,boxes
def legend(d,y,still):
    for i,s in enumerate(['外壳','磁芯 1','磁芯 2','PCB','电池']):
        x=30+116*i;d.rounded_rectangle((x,y-8,x+20,y+8),3,fill=COL[i])
        text(d,x+26,y,s,17,NOTE)
    if still:
        text(d,620,y,'白箭头为参考磁向     十字为全质量质心     体积按芯号排列     坐标单位 mm',17,NOTE)
        return
    text(d,620,y,'白箭头随芯体变形     十字为全质量质心     橙色三角为合力作用点投影     坐标单位 mm',17,NOTE)
def render(scenes,k,title,still=False):
    W=1664;step=202;top=112;Hh=top+step*len(scenes)+62
    im=Image.new('RGB',(W,Hh),'white');d=ImageDraw.Draw(im)
    d.rectangle((0,0,W,65),fill=INK)
    text(d,28,33,title,28,'white',True)
    if still:
        text(d,W-26,34,'初始装配    /    每件按对应试验的实际磁向',20,'#d7edea',False,'rm')
    else:
        angle=2*np.pi*k/40
        text(d,W-128,33,f'{3*k:03d} ms      {k/40:.2f} T     圆场 {k%40*9:03d}°',21,'white',True,'rm')
        o=np.array([W-66.,32.])
        d.ellipse((*tuple(o-24),*tuple(o+24)),outline='#9fc1cd',width=1)
        arrow(d,o,o+22*np.clip(k/40-2,0,1)*np.array([np.cos(angle),-np.sin(angle)]),'#ffce7b',3)
        d.rectangle((0,63,int(W*k/320),66),fill='#18b4a3')
    text(d,26,90,'构型   /   磁向设置',17,NOTE,True)
    text(d,240,90,'侧视     X – Y',17,NOTE,True);text(d,957,90,'俯视     X – Z',17,NOTE,True)
    text(d,1636,90,'固定地面坐标    ·    无形变放大',16,NOTE,False,'rm')
    scale=5.8 if still else 4.95
    x0=-6 if still else -10
    for i,sc in enumerate(scenes):
        y=top+i*step
        d.rectangle((0,y,W,y+step-2),fill=PAPER if i%2==0 else '#fcfdfd')
        d.line((0,y+step-1,W,y+step-1),fill='#d8e4e9')
        text(d,23,y+25,sc.name,22,INK,True)
        tag={'native':'历史原向','common':'共同磁向','paired':'配对磁向'}[sc.mode]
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
            cm0=sc.y['cm'][160 if k>=160 else 0];u=cm-cm0
            labels=[f'ΔX   {u[0]:+.3f} mm',f'ΔZ   {u[2]:+.3f} mm',f'侧倾  {sc.roll[k]:+.2f}°',f"{'段均' if sc.partial else '承载'}  {sc.y['load'][k]:.2f} 倍重"]
        for j,v in enumerate(labels):text(d,23,y+86+j*28,v,17,[COL[1],COL[2],NOTE,NOTE][j] if still else NOTE)
        p,boxes=sc.points(k)
        for j,left in [(1,230),(2,943)]:
            origin=np.array([left-scale*x0,y+(168 if j==1 else 90)])
            def pix(x):return origin+x[..., [0,j]]*[scale,-scale]
            for x in range(0,121 if not still else 101,20):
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
def movie(scenes,name,title,preview=False):
    FIG.mkdir(exist_ok=True)
    img=render(scenes,0,title,True);img.save(FIG/(name+'.png'))
    if preview:return
    w,h=img.size
    proc=imageio_ffmpeg.write_frames(str(FIG/(name+'.mp4')),(w,h),fps=15,codec='libx264',quality=8,macro_block_size=2,output_params=['-threads','1','-movflags','+faststart'])
    proc.send(None);gif=[]
    for k in range(0,321,2):
        f=render(scenes,k,title+'    ·    Δ 位移以 '+('4T' if k>=160 else '0T')+' 为起点')
        proc.send(f.tobytes())
        if k>=160 and name=='shortlist':
            g=f.resize((1080,round(h*1080/w)),Image.Resampling.LANCZOS)
            gif.append(g.quantize(112,dither=Image.Dither.NONE))
    proc.close()
    if gif:gif[0].save(FIG/'scored.gif',save_all=True,append_images=gif[1:],duration=80,loop=0,optimize=True,disposal=1)
def main():
    if len(sys.argv)>1 and sys.argv[1]=='demo':
        a=[Scene('N17005_common'),Scene('B03_common'),Scene('R2_corrected_native')]
        render(a,316,'同相位回放').save(ROOT.parent/'local'/'sample.png')
        return
    spec=read(ROOT.parent/'study'/'selection.json') if (ROOT.parent/'study'/'selection.json').exists() else {}
    for k in (sys.argv[1:] or ['shortlist','N_common','B_common','N_paired','B_paired','history']):
        print(k,flush=True)
        if k=='shortlist':ids=spec['recommended'];title='入选起点    /    自研 8T'
        elif k=='edge':ids=[r['run_id'] for r in rows()+expanded() if r['id']=='N17001'];title='N17001    /    边缘单元复核'
        elif k=='history':ids=[r['run_id'] for r in rows() if r['group']=='history'];title='历史原向    /    自研 8T'
        else:
            group,mode=k.split('_')
            ids=[r['run_id'] for r in rows() if r['group']==group and r['mode']==mode]
            title=('探索组' if group=='N' else '稳妥组')+'    /    '+('共同磁向' if mode=='common' else '配对磁向')
        movie([Scene(u) for u in ids],k,title)
if __name__=='__main__':main()
