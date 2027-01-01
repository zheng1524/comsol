"""Exact level-set geometry for the MAG-020 seed. Does not call a dynamic solver."""
from seed20 import np, seed, mp, HERE, INPUT, read
import art18 as a
from art18 import label, plt, Line2D, INK, NOTE, GRID, TEAL, BLUE, PUR, Rectangle
PIC=HERE/'figures';PIC.mkdir(exist_ok=True)
COL=['#a3c5d2','#008676','#e69b34','#9259ab','#2f5dab']
def save(f,name):
    for ext in ('png','pdf','svg'):
        f.savefig(PIC/(name+'.'+ext),dpi=230,metadata={'Creator':'MAG-020'})
    plt.close(f)
def shape(turned=False):
    if turned:
        f=a.plate('K1 与 K1R    同一机身的两个安装朝向',
            '整机绕竖直轴转动 180°，PCB、电池和磁芯随之转动。世界坐标始终不变。两图同视角、同尺度，内部部件叠加显示。',2,'MAG-020   /   安装与驱动')
        pair=[('K1','电池靠前',NOTE),('K1R','PCB 靠前',TEAL)]
    else:
        f=a.plate('K1    两端加宽，中段留出弯曲空间',
            '保留原有材料用量、两芯充磁方向、PCB 和电池布局。上排两种构型采用相同视角和尺度，外壳内的部件叠加显示。',1,'MAG-020   /   初形设计')
        pair=[('B03','上轮参照',NOTE),('K1','新初形',TEAL)]
    a.CENTER=np.array([50.,6.5,0.])
    a.BODY=COL[:3]
    for j,(n,title,c) in enumerate(pair):
        pose,d=seed(n)
        x=.045+.465*j
        label(f,x,.802,n+'    '+title,13.8,c,1)
        ax=f.add_axes([x-.01,.498,.455,.274])
        a.robot(ax,d,pose)
        ax.set(xlim=(-42,42),ylim=(-15.3,15.3))
        a0=mp.inspect(pose,d)
        length,height,width=a0['spans']
        label(f,x+.214,.474,f'长 {length:.2f}     宽 {width:.2f}     高 {height:.2f} mm',10.2,NOTE,0,'center')
    a.rule(f,.435)
    name=pair[-1][0]
    label(f,.045,.397,name+'    中线纵剖面',13,INK,1)
    for k,(txt,c,x) in enumerate(zip(['水凝胶','后磁芯','前磁芯','电池','PCB'],COL,[.353,.492,.621,.749,.868])):
        f.add_artist(Line2D([x,x+.022],[.397,.397],transform=f.transFigure,lw=7,color=c))
        label(f,x+.034,.398,txt,10.8,INK)
    ax=f.add_axes([.041,.104,.918,.266])
    pose,d=seed(name)
    assert mp.Z[26]==0.
    for src,c in zip(d,COL):
        ax.contourf(mp.X,mp.Y,src[:,:,26].T,levels=[0,100],colors=[c])
    for i,((x,z,_),(w,h)) in enumerate(zip(pose['Q'],[(10,2.5),(18,4)])):
        ax.add_patch(Rectangle((x-w/2,z-h/2),w,h,fc=COL[3+i],ec='white',lw=.7))
    centres=[(25,6.8),(79,6.75)] if turned else [(21,6.75),(75,6.8)]
    for (x,z),angle in zip(centres,pose['angles']):
        v=2.95*np.array([np.cos(np.deg2rad(angle)),np.sin(np.deg2rad(angle))])
        start=np.array([x,z])
        ax.annotate('',xy=start+v,xytext=start-v,arrowprops=dict(arrowstyle='-|>',lw=1.9,color='white',mutation_scale=15))
    for x1,x2,cap in [(12.35,25 if turned else 22.5,'后端支撑面'),(77.5 if turned else 75,87.65,'前端支撑面')]:
        ax.plot([x1,x2],[.31,.31],color=TEAL,lw=2.6,solid_capstyle='round')
        ax.text((x1+x2)/2,-1.4,cap,va='center',ha='center',size=10.4,c=TEAL,weight='bold')
    ax.annotate('中部底面比两端高 1.72 mm',xy=(43.5 if turned else 56.5,2.37),xytext=(53. if turned else 47.,-1.4),
        color=INK,ha='center',va='center',size=10.6,arrowprops=dict(arrowstyle='-',color=NOTE,lw=1.05))
    ax.set(aspect='equal',xlim=(6.,94.),ylim=(-3.2,12.9))
    ax.set_axis_off()
    a.foot(f,'白箭头为两芯充磁方向。剖面取 Y = 0，向右为前进 +X，向上为高度 +Z。图示为未加载的设计几何。','质量 17.68 g    /    最小间隙 1.54 mm')
    save(f,'02_mount' if turned else '01_design')
if __name__=='__main__':
    shape()
    shape(True)
