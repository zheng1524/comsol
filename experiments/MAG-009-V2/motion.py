"""Render the saved 4T..8T state. The camera and world coordinates never follow the body."""
import numpy as np
from scipy.ndimage import map_coordinates
from PIL import Image
from drawing import (Page,design,contours,legend,INK,MUTE,NEG,POS,TEAL,CASE,BODY,BG,
                     LINE,WHITE,YELLOW,OUT)
from mapping import SEEDS,bay,rows,centers,read
from boundary import eval_rbf

def port_rim(g,q):
    c,R,_=bay(g,q['pose'])
    p=np.c_[[-3.,3.],[-3.25,-3.25],[0.,0.]]@R.T+c
    ray=R[:,1]
    x,y=rows(g)[:,:2].T
    t=np.zeros(2)
    for _ in range(12):
        a=p-t[:,None]*ray
        t+=(a[:,1]-np.interp(a[:,0],x,y)+eval_rbf(a,centers(g)[0],q['body']))/ray[1]
    return p-(t+.08)[:,None]*ray

class Movie:
    def __init__(self,tag):
        name=tag.split('_')[0]
        self.tag=tag
        self.score=read(OUT/'runs'/(tag+'.json'))['J']
        g=SEEDS[name]
        q=design(tag)
        c,R,_=bay(g,q['pose'])
        curves=contours(name,q)
        self.rigid=(curves.pop()-c)@R
        curves.append(port_rim(g,q))
        self.curves=curves
        with np.load(OUT/'tracks'/(tag+'.npz')) as f:
            self.cm=f['cm'][160:]
            self.r=f['R'][160::2]
            nodes=f['nodes']
            self.offset=f['offset']
            size=np.array([len(np.unique(x)) for x in nodes.T])
            step=(nodes[-1]-nodes[0])/(size-1)
            self.indices=[((v-nodes[0])/step).T for v in curves]
            self.disp=f['displacement'][80:].reshape(-1,*size,3).astype('f8')*.001
            assert all(np.all((i>=0)&(i<=size[:,None]-1)) for i in self.indices)
        self.dx=self.cm[:,0]-self.cm[0,0]
    def panel(self,page,x,y,t):
        scale=10
        origin=np.array([x+54,y+202])
        def project(p):
            return p[...,:2]*[scale,-scale]+origin
        delta=self.dx[2*t]
        title=self.tag.split('_')[0]+('   /   初形' if self.tag.endswith('_0') else '   /   第 '+self.tag.split('_')[-1]+' 步')
        page.text(x+23,y+22,title,19,INK,True)
        page.text(x+551,y+22,f'J  {self.score:+.4f}  mm/周期',17,TEAL if self.score>0 else '#A4401F',True,'rm')
        ground=origin[1]
        for i in range(0,51,5):
            u=x+54+i*scale
            page.line([(u,y+46),(u,ground)],'#E1ECEE',.7)
            page.line([(u,ground),(u,ground+5)],MUTE,1)
        page.line([(x+20,ground),(x+552,ground)],MUTE,1.7)
        page.text(x+24,ground+19,'4T 起累计位移',14,MUTE)
        page.text(x+551,ground+19,f'{delta:+.3f} mm',17,INK,True,'rm')
        def deform(i):
            d=self.disp[t]
            move=np.column_stack([map_coordinates(d[...,k],self.indices[i],order=1,prefilter=False) for k in range(3)])
            return project(self.curves[i]+self.offset+move)
        a,b,c,edge=map(deform,range(4))
        for body,color in [(a,BODY),(b,POS),(c,NEG)]:
            page.poly(body,color)
            page.line(body,INK,1.)
        r=self.r[t]
        corner=project(np.array([[-3.,-3.25,0],[3.,-3.25,0]])@r[3:].T+r[0])
        page.poly(np.vstack([edge,corner[::-1]]),WHITE)
        page.line([edge[0],corner[0]],MUTE,1)
        page.line([edge[1],corner[1]],MUTE,1)
        box=project(self.rigid@r[3:].T+r[0])
        page.poly(box,CASE)
        page.line(box,INK,1)
        cm=project(self.cm[2*t])
        page.dot(*cm,5.5,INK)
        page.dot(*cm,4,YELLOW)
        first=project(self.cm[0])
        page.line([(first[0],y+47),(first[0],y+58)],INK,1.4)
        page.line([(first[0],y+47),(cm[0],y+47)],TEAL,2.)
        page.dot(cm[0],y+47,3.4,TEAL)
        trace=np.c_[np.linspace(x+31,x+547,len(self.dx)),y+272-35*self.dx]
        for k in range(5):
            s=x+31+129*k
            page.line([(s,y+244),(s,y+310)],LINE,1)
            page.text(s,y+321,f'{k+4}T',12,MUTE,False,'mm')
        page.line([(x+30,y+272),(x+548,y+272)],LINE)
        page.line(trace,MUTE,1)
        if t:page.line(trace[:2*t+1],TEAL,2.4)
        page.dot(*trace[2*t],3.7,TEAL)

def frame(movies,t):
    page=Page(1150,810)
    page.box(0,0,1150,76,INK)
    page.text(22,25,'MAG 009   /   同相位运动',22,WHITE,True)
    page.text(22,55,'标准网格   ·   固定世界坐标   ·   形变与位移 × 1   ·   +X 向右',15,'#B9DCDD')
    page.text(1120,34,f't  =  {4+t/20:.2f} T',23,WHITE,True,'rm')
    page.box(794,56,326,4,MUTE)
    if t:page.box(794,56,326*t/80,4,'#72D8CA')
    for i,m in enumerate(movies):m.panel(page,(i%2)*575,84+(i//2)*339,t)
    page.line([(575,92),(575,749)],LINE)
    page.line([(22,417),(1128,417)],LINE)
    page.box(0,762,1150,48,BG)
    legend(page,23,785,[(BODY,'PVA'),(NEG,'−X 磁芯'),(POS,'+X 磁芯'),(CASE,'刚舱'),(YELLOW,'质心')])
    page.text(1109,786,'10 mm',14,INK,True,'rm')
    page.line([(939,786),(1039,786)],INK,3)
    page.text(908,786,'参考中面投影   /   每周期 20 帧   /   慢放',15,MUTE,False,'rm')
    return page.final()

if __name__=='__main__':
    choice=read(OUT/'chosen.json')
    movies=[Movie(t) for t in ['U0_0',choice['U0'],'H12p_0',choice['H12p']]]
    frames=[]
    for t in range(81):
        im=frame(movies,t)
        if t==0:pal=im.quantize(colors=192,method=Image.Quantize.MEDIANCUT)
        frames.append(im.quantize(palette=pal,dither=Image.Dither.NONE))
    frames[0].save(OUT/'motion.gif',save_all=True,append_images=frames[1:],
        loop=0,duration=[80]*80+[1300],optimize=True,disposal=1)
