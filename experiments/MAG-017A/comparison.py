from pathlib import Path
import json, numpy as np,matplotlib as mpl
mpl.use('Agg')
from matplotlib import pyplot as plt
from matplotlib import font_manager
from matplotlib.lines import Line2D
from matplotlib.patches import FancyArrowPatch, Rectangle
from matplotlib import patheffects
from scipy.spatial import ConvexHull
from scipy.spatial.transform import Rotation
from scipy import ndimage as nd
fonts={f.name for f in font_manager.fontManager.ttflist}
mpl.rcParams['font.family']=next(f for f in ['Noto Sans CJK SC','Noto Sans CJK JP','Microsoft YaHei','SimHei','Arial Unicode MS'] if f in fonts)
mpl.rcParams['axes.unicode_minus']=False
ink='#122c46';teal='#007a76';mut='#49647d';rule='#d6e1e8'
pal=['#e7eff4','#f39342','#8e77c9','#344f6d','#0e938a']
ec=['#6788a2','#ac561d','#6147a2','#132e47','#006b65']
def inserts(d):
    t=np.arange(160)*np.pi/80
    q=np.vstack([np.c_[5*np.cos(t),np.full_like(t,h),5*np.sin(t)] for h in (-1.25,1.25)])
    a,b=d['tilt_deg']
    R=Rotation.from_rotvec(np.deg2rad([a,0,b])).as_matrix()
    return [q@R.T+d['Q'][0],np.array(list(__import__('itertools').product([-9,9],[-2,2],[-6.5,6.5])))+d['Q'][1]]

def plot(ax,p,keep):
    a=np.load(p)['a'];meta=json.loads(p.with_suffix('.json').read_text())
    d=meta['pose'];geo=meta['geometry']
    col=keep-1
    shift=[0,-1,-13][keep]
    X=np.arange(a.shape[1])*.5-1
    Y=np.arange(a.shape[1+keep])*.5+shift
    markers=[]
    for k,f in enumerate(a):
        u=f.max(axis=3-keep).T
        ax.contourf(X,Y,u,levels=[0,24],colors=[pal[k]],alpha=1. if not k else .91)
        ax.contour(X,Y,u,levels=[0],colors=[ec[k]],linewidths=1.0)
        if k and not col:
            m=nd.distance_transform_edt(u>0)
            other=a[3-k].max(axis=2).T>0
            m[other]*=.18
            for pp in inserts(d):
                pin=pp[:,[0,keep]]
                mesh=np.stack(np.meshgrid(X,Y),axis=-1)
                m[np.all((mesh>=pin.min(0))&(mesh<=pin.max(0)),axis=-1)]*=.23
            iy,ix=np.unravel_index(np.argmax(m),m.shape)
            theta=np.radians(d['angles'][k-1])
            markers.append((np.array([X[ix],Y[iy]]),theta))
    for k,P in enumerate(inserts(d),3):
        U=P[:,[0,keep]]
        H=ConvexHull(U)
        ax.fill(*U[H.vertices].T,fc=pal[k],ec=ec[k],lw=.9,alpha=.92)
    for c,th in markers:
        off=np.array([np.cos(th),np.sin(th)])*3.05
        ptr=FancyArrowPatch(c-off,c+off,arrowstyle='-|>',mutation_scale=9,shrinkA=0,shrinkB=0,lw=1.6,color=ink)
        ptr.set_path_effects([patheffects.Stroke(linewidth=2.7,foreground='white'),patheffects.Normal()])
        ax.add_patch(ptr)
    if not col:ax.axhline(1.5,c='#9cb6c5',lw=.7,zorder=-.5)
    ax.set(xlim=(0,100),ylim=((-2.5,22.5) if not col else (12.5,-12.5)))
    ax.axis('off')
def draw(keep,filename):
    fig=plt.figure(figsize=(13.6,11.95),facecolor='white')
    def tx(x,y,t,s=11,c=ink,b=False,al='left'):
        fig.text(x,y,t,ha=al,va='center',fontsize=s,color=c,weight='bold' if b else 'normal')
    def line(y,x=.029,w=.943,col=rule,wd=.85):
        fig.add_artist(Line2D([x,x+w],[y,y],transform=fig.transFigure,lw=wd,c=col))
    tx(.03,.962,'MAG-017A    /    V2　　初始构型对照',12,teal,True)
    tx(.97,.962,'同尺度侧视   ·   +X 向右' if keep==1 else '同尺度俯视   ·   +X 向右，+Z 向下',11,mut,False,'right')
    tx(.03,.917,'两条设计路线，共用相同的材料用量与负载',21.5,ink,True)
    for xa,k,t in [(.032,0,'硅胶外壳'),(.155,1,'磁芯 1'),(.258,2,'磁芯 2'),(.361,3,'电池'),(.449,4,'PCB')]:
        fig.add_artist(Rectangle((xa,.868),.016,.012,transform=fig.transFigure,facecolor=pal[k],ec=ec[k],lw=.8))
        tx(xa+.022,.874,t,10.7,mut)
    tx(.969,.874,'箭头为原始充磁方向，未按运动性能排序' if keep==1 else '两芯可能在投影中重叠，未按运动性能排序',10.4,mut,False,'right')
    tx(.03,.824,'探索型',15,ink,True);tx(.119,.824,'独立生成，允许横向偏置与上下错位',10.5,mut)
    tx(.521,.824,'稳妥型',15,ink,True);tx(.61,.824,'左右对称，低矮外壳与简单的圆角磁芯',10.5,mut)
    N=sorted(Path('design').glob('N*.npz'));B=sorted(Path('design').glob('B*.npz'))
    rows=[[N,B],[['两端分置','双芯居中','电池居中','横向并排','板上置芯','横向错位'],['器件靠左','交换板电位置','两端等量','板电叠放','电池夹在芯间','双芯靠左']]]
    for j,xx in enumerate([.03,.521]):
        for i in range(7):
            if i<6:
                f=rows[0][j][i];label=rows[1][j][i];y=.748-.093*i
                line(y+.047,xx,.448)
            else:
                f=Path('history')/('S00.npz' if not j else 'R2_corrected.npz')
                label=['历史起点','更新两轮后'][j];y=.130
            stat=json.loads(f.with_suffix('.json').read_text())
            tx(xx,y+.023,f.stem,12.2 if i<6 or not j else 10.7,teal if i==6 else ink,True)
            tx(xx,y,label,10,mut)
            tx(xx,y-.023,'%.1f mm'%stat['geometry']['spans'][0],9.5,mut)
            ax=fig.add_axes([xx+.089,y-.051,.358,.102],aspect='equal')
            plot(ax,f,keep)
    line(.233)
    tx(.03,.209,'历史候选',13,teal,True);tx(.147,.209,'同一设计家族，两个版本均可入选。几何差异较小，具体改动见体积数据。',10.5,mut)
    line(.072)
    tx(.03,.048,'各件净硅胶 10,400 mm³，双芯共 2,800 mm³。数字为长度。分组只表示设计思路，运动稳定性待统一复测。',10.4,mut)
    line(.052,.885,.0716,ink,1.8)
    tx(.92,.035,'20 mm',9.2,ink,True,'center')
    fig.savefig(filename+'.png',dpi=167);fig.savefig('../'+filename+'_small.png',dpi=84);plt.close(fig)
if __name__=='__main__':
    draw(1,'MAG017A_V2_candidates')
    draw(2,'MAG017A_V2_top')
