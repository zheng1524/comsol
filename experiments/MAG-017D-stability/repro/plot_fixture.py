"""Reproduce the shared starting fixture and six-turn scoring diagram."""
from pathlib import Path
import numpy as np
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch, Rectangle, Wedge, Circle, Arc
from matplotlib.lines import Line2D
from matplotlib.path import Path as MPath
mpl.rcParams.update({'font.family':'sans-serif','font.sans-serif':['Noto Sans CJK SC','Noto Sans CJK JP','Microsoft YaHei','PingFang SC','DejaVu Sans'],'mathtext.fontset':'dejavusans','axes.unicode_minus':False})
ink='#152e44'
green='#007d70'
blue='#326b91'
muted='#496478'
faint='#d7e2e7'
orange='#bc5324'
fig=plt.figure(figsize=(14.6,8.35),facecolor='white')
def tx(x,y,s,size=12,c=ink,w='normal',ha='left',**kw):
    fig.text(x,y,s,color=c,fontsize=size,weight=w,ha=ha,va='center',**kw)
def rule(x,y,u,v,c=faint,lw=1.05):
    fig.add_artist(Line2D([x,u],[y,v],lw=lw,transform=fig.transFigure,color=c))
def axx(bounds,x,y):
    a=fig.add_axes(bounds)
    a.set(xlim=x,ylim=y)
    a.set_aspect('equal')
    a.axis('off')
    return a
def tt(a,x,y,s,size=11,c=ink,w='normal',ha='center'):
    a.text(x,y,s,fontsize=size,color=c,weight=w,ha=ha,va='center')
def li(a,x,y,X,Y,c=muted,lw=1,ls='-'):
    a.plot([x,X],[y,Y],color=c,lw=lw,ls=ls)
def arr(a,x,y,X,Y,c=ink,style='-|>',lw=1.3,ms=11):
    a.add_patch(FancyArrowPatch((x,y),(X,Y),arrowstyle=style,shrinkA=0,shrinkB=0,mutation_scale=ms,color=c,linewidth=lw))
def turn(a,c,r):
    ang=np.deg2rad(np.linspace(70,-49,161))
    points=np.column_stack([c[0]+r*np.cos(ang),c[1]+r*np.sin(ang)])
    a.add_patch(FancyArrowPatch(path=MPath(points),arrowstyle='-|>',color=green,lw=2.15,mutation_scale=15))
tx(.048,.947,'MAG-017D     /     C 方案',12,green,'bold')
tx(.953,.947,'统一外磁场     ·     固定时间步长',11,muted,ha='right')
tx(.047,.868,'所有构型按同一工装基准摆放',26,ink,'bold')
tx(.953,.86,'六种初始形态，七组各做一次正算',13,muted,ha='right')
rule(.048,.805,.952,.805)
tx(.048,.751,'01    磁铁对准设计框中线',15,ink,'bold')
tx(.517,.751,'02    先静止预载，再旋转六圈',15,ink,'bold')
rule(.478,.749,.478,.121)
a=axx([.024,.115,.433,.581],[-36,147],[-128,42])
dash=(0,(4,3))
a.add_patch(Rectangle((0,0),100,18,ec=blue,fc='#edf5f9',lw=1.45,ls=dash))
li(a,-24,0,127,0,ink,1.6)
arr(a,118,0,129,0)
tt(a,134,0,'+X',10,ink,'bold','left')
arr(a,-17,0,-17,24)
tt(a,-17,30,'+Y',10,ink,'bold')
tt(a,51,9,'设计框',11,blue,'bold')
li(a,0,20,0,34,muted,.85)
li(a,100,20,100,34,muted,.85)
arr(a,0,30,100,30,muted,'<->',1.1)
a.text(50,30,'100 mm',ha='center',va='center',fontsize=11,color=ink,weight='bold',bbox={'boxstyle':'square,pad=.3','fc':'white','ec':'none'})
tt(a,0,-7,'0',10,muted)
tt(a,100,-7,'100',10,muted)
tt(a,0,-20,'运动面  Y = 0',10.8,muted,ha='left')
li(a,50,18,50,13,green,1.35,dash)
li(a,50,4,50,-70,green,1.35,dash)
a.scatter([50],[0],s=34,color=green,zorder=5)
tt(a,55,-31,'工装中线',11,green,'bold','left')
tt(a,55,-40,'X = 50，Z = 0',10.5,green,ha='left')
li(a,50,-95,119,-95,muted,.8,dash)
arr(a,113,0,113,-95,ink,'<->',1.3)
tt(a,118,-50,'95 mm',11,ink,'bold','left')
turn(a,(50,-95),31.8)
for d,col in [(0,'#c96033'),(180,blue)]:
    a.add_patch(Wedge((50,-95),25,d,d+180,ec='white',lw=1,fc=col))
tt(a,50,-82,'N',13,'white','bold')
tt(a,50,-108,'S',13,'white','bold')
a.scatter([50],[-95],s=26,color=ink,zorder=5)
tt(a,0,-80,'球形永磁铁',11,ink,'bold','center')
tt(a,0,-90,'直径 50 mm',10.5,muted)
tt(a,0,-100,'起始 N 极朝上',10.5,muted)
tt(a,87,-116,'顺时针',11,green,'bold','left')
tt(a,87,-125,'从 +Z 侧看',10,muted,ha='left')
tx(.517,.675,'400 rpm',21,green,'bold')
tx(.677,.676,'150 ms / 圈',18,ink,'bold')
tx(.951,.676,'6.67 Hz',17,muted,ha='right')
left=.521
right=.95
q=(right-left)/8
def xx(i):return left+q*i
tx(xx(1),.58,'静磁场  2T',11.5,orange,'bold','center')
tx(xx(5),.58,'匀速旋转  6T',11.5,green,'bold','center')
for i in range(8):
    fig.add_artist(Rectangle((xx(i),.484),q,.065,transform=fig.transFigure,
                         fc=('#fae6d9' if i<2 else green if i%2==0 else '#258d82'),ec='white',lw=.95))
    tx(xx(i+.5),.518, str(i-1) if i>=2 else '·',12,'white' if i>=2 else orange,'bold','center')
for i,s in [(0,'0'),(2,'300'),(8,'1,200 ms')]:
    rule(xx(i),.484,xx(i),.465,muted,1.1)
    tx(xx(i),.44,s,11,ink,'bold','center' if i==2 else 'left' if i==0 else 'right')
tx(.521,.35,'唯一评分    六圈内整机质心沿 +X 的净位移',13,ink,'bold')
tx(.521,.275,r'$S_{6}=X(1{,}200\;\mathrm{ms})-X(300\;\mathrm{ms})$',20,green)
rule(.521,.209,.95,.209)
tx(.521,.157,'固定步长  1 ms',11.6,muted)
tx(.73,.157,'每 1 ms 记录一次',11.6,muted,ha='center')
tx(.95,.157,'共 1201 帧',11.6,muted,ha='right')
rule(.048,.094,.952,.094)
tx(.048,.05,'球心固定在 (50, −95, 0) mm。更换构型或充磁方向时，保持工装位置、球心、起始磁极方向与转速一致。',11,muted)
fig.savefig(Path(__file__).resolve().parent/'MAG017D_fixture.png',dpi=175)
