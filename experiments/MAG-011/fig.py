"""MAG-011 evidence rendering. All geometry and frames use fixed metric scaling."""
from material import *
from PIL import Image,ImageDraw,ImageColor,ImageFont
from functools import lru_cache
from collections import Counter
from select_shapes import fetch

INK='#112E40';MUTE='#486075';BG='#EFF5F7';WHITE='#FFFFFF';LINE='#D1DFE4'
TEAL='#00786F';GEL='#76C9BE';CORES=['#E47739','#365DB0','#9B539B']
BAY='#384C5B';GOLD='#FFCF4D';RED='#CB3925';BLUE='#2560B1'
def rgb(c):return np.array(ImageColor.getrgb(c))
@lru_cache(None)
def font(size,bold):
    key='MAG_FONT_BOLD' if bold else 'MAG_FONT'
    return ImageFont.truetype(os.getenv(key,'C:/Windows/Fonts/'+('msyhbd.ttc' if bold else 'msyh.ttc')),size)
class Page:
    def __init__(self,w,h,title,sub,ix='',s=2):
        self.s=s;self.w=w;self.h=h
        self.im=Image.new('RGB',(w*s,h*s),WHITE)
        self.d=ImageDraw.Draw(self.im)
        self.rect(0,0,w,84,INK)
        self.text(24,22,'MAG 011     /     '+ix,14,'#8DE0D2',True)
        self.text(24,56,title,24,WHITE,True)
        self.text(w-24,51,sub,16,WHITE,False,'rm')
    def text(self,x,y,t,size=15,color=INK,b=False,anchor='lm'):
        self.d.text((round(x*self.s),round(y*self.s)),str(t),font=font(round(size*self.s),b),fill=color,anchor=anchor)
    def rect(self,x,y,w,h,c):self.d.rectangle(tuple(round(t*self.s) for t in (x,y,x+w,y+h)),fill=c)
    def line(self,pts,color=LINE,width=1):
        self.d.line([tuple(z) for z in np.rint(np.array(pts)*self.s).astype(int)],fill=color,width=round(width*self.s),joint='curve')
    def dot(self,x,y,r,c):self.d.ellipse(tuple(round(t*self.s) for t in (x-r,y-r,x+r,y+r)),fill=c)
    def bitmap(self,x,y,w,h,data,method=Image.Resampling.BILINEAR):
        img=Image.fromarray(np.asarray(data,dtype='uint8')).resize((round(w*self.s),round(h*self.s)),method)
        self.im.paste(img,(round(x*self.s),round(y*self.s)))
    def legend(self,y,items,x=24):
        for c,t in items:
            self.rect(x,y-5,11,11,c)
            self.text(x+18,y,t,14,MUTE)
            x+=int(font(14,False).getlength(t))+43
    def key(self,y):
        self.legend(y,[(GEL,'纯胶'),*[(c,'芯 '+str(i+1)) for i,c in enumerate(CORES)],(BAY,'电子舱')])
    def final(self):
        return self.im.resize((self.w,self.h),Image.Resampling.LANCZOS) if self.s!=1 else self.im
    def save(self,p):
        p.parent.mkdir(exist_ok=True,parents=True)
        buf=p.with_suffix('.part')
        self.final().save(buf,format='PNG');buf.replace(p)

ART=OUT/'figures'
def arrow(p,x,y,angle,l=16):
    z=np.deg2rad(angle)
    a=np.array([np.cos(z),-np.sin(z)]);b=np.array([-a[1],a[0]])
    end=np.array([x,y])+a*l*.62
    for color,w in [(INK,4.5),(WHITE,2.)]:
        p.line([end-l*a,end],color,w)
        p.line([end-5*a-4*b,end,end-5*a+4*b],color,w)
def slice_image(f,c,view,mode='solid',baseline=None,res=5):
    if view=='end':
        axes=[2,1];cen=[0,9];width=[26,20]
    elif view=='top':
        axes=[0,2];cen=[50,0];width=[102,26]
    else:
        axes=[0,1];cen=[50,9];width=[102,20]
    shape=tuple(int(z*res) for z in width)
    x0,x1=[np.linspace(o-h/2,o+h/2,n) for o,h,n in zip(cen,width,shape)]
    a,b=np.meshgrid(x0,x1[::-1],indexing='xy')
    other=3-sum(axes)
    coords=[(v-LO[i])/H for i,v in zip(axes,[a,b])]
    def masks(fs):
        parts=[]
        for z in fs:
            if view=='mid':g=z[:,:,len(Z)//2]
            else:g=np.max(z,axis=other)
            if view=='end':g=g.T
            parts.append(nd.map_coordinates(g,coords,order=1,mode='nearest')>0)
        case=(abs(a-c[axes[0]])<DIM[axes[0]]/2)&(abs(b-c[axes[1]])<DIM[axes[1]]/2)
        if view=='mid':parts[0]&=~((abs(a-c[0])<3)&(b<c[1]-3.25))
        return [*parts,case]
    A=masks(f)
    image=np.full((*a.shape,3),255,dtype='u1')
    colors=[GEL,*CORES[:len(f)-1],BAY]
    if baseline is not None:
        B=masks(baseline)
        for j,(m,u) in enumerate(zip(A,B)):
            if mode=='overlay':
                for q,h,col in [(u,2,INK),(m,1,RED)]:
                    line=nd.binary_dilation(q,iterations=h)^nd.binary_erosion(q,iterations=h)
                    image[line]=rgb(col)
            else:
                image[u&m]=rgb('#E3ECEE' if not j else '#B8C7CD')
                image[u&~m]=rgb(BLUE);image[m&~u]=rgb(RED)
    else:
        for j,(z,color) in enumerate(zip(A,colors)):
            if mode=='cores' and (j==0 or j==len(f)):continue
            image[z]=rgb(color)
            image[z&~nd.binary_erosion(z)]=rgb(TEAL if j==0 else INK)
        if view=='top' and mode!='cores':
            port=(abs(a-c[0])<3)&(abs(b-c[2])<4)
            image[port]=rgb('#DCE6E8')
    return image
def draw_shape(p,x,y,ratio,f,c,view='mid',mode='solid',angles=None,baseline=None):
    w,h=(26,20) if view=='end' else ((102,26) if view=='top' else (102,20))
    a=slice_image(f,c,view,mode,baseline,11 if baseline is not None else 6)
    p.bitmap(x,y,w*ratio,h*ratio,a)
    if angles is not None:
        for i,t in enumerate(angles):
            cen=XYZ[(f[i+1]>0).ravel()].mean(0)
            arrow(p,x+(cen[0]+1)*ratio,y+(19-cen[1])*ratio,t,ratio*4.5)

def heat(s,lo=0.,hi=1.,signed=False):
    s=np.asarray(s,dtype=float)
    t=np.clip((s-lo)/(hi-lo),0,1) if not signed else np.clip(abs(s)/hi,0,1)
    base=rgb('#F1F5F6')
    target=rgb('#00786F') if not signed else np.where((s>0)[...,None],rgb(RED),rgb(BLUE))
    out=base+(target-base)*np.nan_to_num(t[...,None])**.75
    out[~np.isfinite(s)]=255
    return out.astype('u1')

def atlas(k,data):
    alltags=data['tags'];n=len(alltags)
    p=Page(1440,180+((n+3)//4)*119,f'{k} 芯   /   全部可行初形',f'{n} 件     ·     同一比例   X 向右     ·     底窗向下','01    几何样本',s=1)
    p.key(112)
    p.text(1410,112,'深绿编号为入选样本    ·    投影显示预埋件，未按仿真成绩排序',15,MUTE,False,'rm')
    for i,t in enumerate(alltags):
        x=12+i%4*356;y=146+i//4*119
        q=fetch(t)
        p.rect(x,y,347,28,BG)
        p.text(x+7,y+14,t,15,TEAL if t in data['chosen'] else INK,True)
        p.text(x+340,y+14,'舱 X %.1f mm'%q['bay'][0],13,MUTE,False,'rm')
        draw_shape(p,x+1,y+32,3.36,base(q),np.array(q['bay']),'side')
        p.line([(x,y+111),(x+346,y+111)])
    p.save(ART/f'all{k}.png')
def diversity(a):
    p=Page(1440,1445,'同预算下的形状与布局差异','只平移对齐外包络质心    ·    同向、等比例','02    两两距离')
    for i,(k,m) in enumerate(a.items()):
        x=23+i*471
        p.text(x,123,k+' 芯   /   '+str(len(m['tags']))+' 件',20,INK,True)
        if not m['tags']:continue
        for j,key in enumerate(('body','core')):
            D=load(OUT/f'D{k}.npz')[key]
            y=161+614*j
            p.text(x,y,['填窗外包络','磁芯并集'][j],16,TEAL,True)
            p.bitmap(x,y+21,420,368,heat(D),Image.Resampling.NEAREST)
            pair=D[np.triu_indices(len(D),1)]
            if not len(pair):continue
            q=m['stats'][j]['q']
            p.text(x,y+418,'Q1    %.3f      中位数    %.3f      Q3    %.3f'%tuple(q),16,INK,True)
            freq,edges=np.histogram(pair,np.linspace(0,1,25))
            for t,h in enumerate(freq):p.rect(x+17.5*t,y+525-78*h/freq.max(),14,78*h/freq.max(),TEAL)
            p.line([(x,y+526),(x+420,y+526)],INK)
            for l in [0,.25,.5,.75,1]:p.text(x+l*420,y+544,l,13,MUTE,False,'mm')
            p.text(x,y+577,'最近邻中位数 %.3f     重复对 %d'%(np.median(m['stats'][j]['nearest']),len(m['stats'][j]['duplicates'])),15,MUTE)
    p.bitmap(27,1392,235,14,heat(np.linspace(0,1,200)[None,:]))
    p.text(274,1399,'浅色 0 形状相同     /     深色 1 无交集。矩阵按各组图册编号排列，直方图统计不重复的样本对。',15,MUTE)
    p.save(ART/'diversity.png')

def gallery(a):
    p=Page(1536,1280,'十二件起点的外形、舱位与充磁方向','纵剖与底视    ·    每组首件为几何中位样本','03    动力学初筛')
    p.key(112);p.text(1507,112,'箭头为参考充磁方向    /    每件初始总长 90–100 mm',15,MUTE,False,'rm')
    for i,(k,m) in enumerate(a.items()):
        for j,t in enumerate(m['chosen']):
            x=18+i*507;y=143+j*274
            d=design(t);f=fields_of(d);c=np.array(d['spec']['bay'])
            p.rect(x,y,482,36,BG)
            p.text(x+10,y+18,t,17,INK,True)
            p.text(x+474,y+18,'  /  '.join('%.1f°'%z for z in d['angles']),15,MUTE,False,'rm')
            draw_shape(p,x+4,y+44,4.6,f,c,'mid',angles=d['angles'])
            draw_shape(p,x+4,y+144,4.6,f,c,'top')
    p.line([(25,1244),(117,1244)],INK,3);p.text(128,1244,'20 mm',15)
    p.text(1505,1244,'单芯按整圆分层    ·    双芯按夹角分层    ·    三芯独立抽样',15,MUTE,False,'rm')
    p.save(ART/'gallery.png')

if __name__=='__main__':
    chosen=read(OUT/'selection.json')
    gallery(chosen)
    diversity(chosen)
    for k,d in chosen.items():
        atlas(k,d)
        log('atlas',k)
