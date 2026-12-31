"""Replot from the archived one-millisecond COMSOL traces, without solving."""
from motion19 import *
import art18 as a
from art18 import plate,label,foot,export,decorate,INK,NOTE,TEAL,BLUE,RED,GRID,plt,Line2D
PIC=HERE/'figures';PIC.mkdir(exist_ok=True);a.PIC=PIC
COL=[NOTE,BLUE,RED]
def replay():
    history()
    hs=rows(OUT/'historical.csv')
    vals=[next(x for x in hs if x['name']==n and x['window']=='full') for n in PRIOR]
    sense=rows(OUT/'sensitivity.csv')
    f=plate('走过的路程、向前的距离和可读的区段有多大差别？',
        'MAG-018 原网格六周期复算。左图为实际质心轨迹，右图为按 PCB 位姿推算的虚拟巡检结果。两图分别使用地面路程和前进距离。',1,'MAG-019  /  先导分析')
    label(f,.056,.805,'质心在地面上走过多少路程',13,INK,1)
    label(f,.552,.805,'沿 X 前进的范围内，哪些位置有稳定读数窗口',12.6,INK,1)
    ax=f.add_axes([.1,.465,.355,.263]);bx=f.add_axes([.603,.465,.335,.263])
    for j,r in enumerate(vals):
        y=2-j
        path=float(r['length']);x=float(r['X']);s=float(r['coverage'])
        ax.barh(y,path,height=.44,color='#dce5ec');ax.barh(y,x,height=.44,color=COL[j])
        ax.text(path+.7,y,f'{path:.1f}',va='center',c=NOTE,fontsize=10)
        ax.text(17,y,f'向前 {x:.2f}',c=COL[j],va='center',size=10,weight='bold')
        bx.barh(y,x,height=.44,color='#dce5ec')
        bx.barh(y,s,height=.44,color=COL[j])
        bx.text(max(s+.25,2.9),y,f'{s:.2f} / {x:.2f} mm',c=COL[j],va='center',size=10,weight='bold')
    for tar,mx,title in [(ax,55,'浅灰为总路程，彩色为净前进量   /   mm'),(bx,14.8,'浅灰为净前进量，彩色为去重覆盖长度   /   mm')]:
        tar.set(xlim=(0,mx),ylim=(-.56,2.56),yticks=[2,1,0],yticklabels=['初形','A','B'])
        tar.set_axisbelow(True);tar.grid(axis='x',color=GRID,lw=.6)
        tar.set_xlabel(title,labelpad=7)
    label(f,.056,.34,'A 减少了横漂，第一步后的回退仍然明显',12.2,BLUE,1)
    label(f,.056,.281,'地面总路程中，只有 0.8% 变成了向前净位移。',10.8)
    label(f,.056,.222,'B 的机体横移增强，但右转 75.57°，导致探测方向偏移。',10.5)
    label(f,.056,.163,'本图按纵向巡检评估，不用于判定横行本身的成败。',10.1,NOTE)
    label(f,.552,.34,'改变采样时长，重新计算可覆盖长度',12.1,TEAL,1)
    for x,t in zip([.557,.692,.801,.905],['曝光','3 ms','6 ms','12 ms']):
        label(f,x,.282,t,10,NOTE,1,'center')
    for j in (0,2):
        h=.225 if j==0 else .168
        label(f,.557,h,'初形' if j==0 else 'B',10,COL[j],1,'center')
        for x,dt in zip([.692,.801,.905],(3,6,12)):
            r=next(z for z in sense if z['window']=='full' and z['name']==PRIOR[j] and int(z['exposure_ms'])==dt and float(z['tolerance'])==.25 and float(z['lane_halfwidth'])==2.5)
            label(f,x,h,f"{float(r['coverage']):.2f} mm",10.3,COL[j],0,'center')
    foot(f,'假设平面距地 30 mm，线宽 5 mm，窗口 6 ms，允许扫动 0.25 mm。未安装或标定真实传感器。','COMSOL  /  位姿回放')
    export(f,'01_replay')

def seeds():
    from matplotlib.patches import Rectangle
    f=plate('先比较两种左右对称的身体布局',
        '相同磁向、驱动和材料总量。外形取自 MAG-017A 的原始隐式曲面。第一对试算的球心为 (50, 0, −68) mm，周期 120 ms。',2,'MAG-019  /  初形')
    colors=['#aac8d4',TEAL,'#df902f','#8757ac',BLUE]
    for i,(name,c) in enumerate(zip(['水凝胶','磁芯 1','磁芯 2','电池','PCB'],colors)):
        x=.08+i*.165
        f.add_artist(Line2D([x,x+.023],[.8,.8],transform=f.transFigure,lw=7,color=c))
        label(f,x+.036,.801,name,10,INK,1)
    for j,n in enumerate(['B05','B03']):
        x=.068+.465*j
        p,fields=seed(n)
        label(f,x,.722,n+('    两块磁芯靠后，PCB 在前' if not j else '    两端分布磁芯，PCB 居中偏后'),12.4,INK,1)
        for k in (0,1):
            ax=f.add_axes([x,.422 if not k else .157,.397,.238])
            for fld,c in zip(fields,colors):
                if not k:ax.contourf(mp.X,-mp.Z,fld.max(1).T,levels=[0,10],colors=[c])
                else:ax.contourf(mp.X,mp.Y+1.2,fld[:,:,26].T,levels=[0,10],colors=[c])
            for h,pt in enumerate(p['Q']):
                y=pt[1]+1.2 if k else -pt[2]
                if not k and h==0:ax.add_patch(plt.Circle((pt[0],y),5,color=colors[3]))
                else:
                    w,d=(10,2.5) if h==0 else (18,4 if k else 13)
                    ax.add_patch(Rectangle((pt[0]-w/2,y-d/2),w,d,fc=colors[3+h],ec='white',lw=.65))
            ax.set_aspect('equal');ax.set(xlim=(6,94),ylim=(-12,12) if not k else (-1,19))
            ax.set_ylabel('俯视 Y' if not k else '侧视 Z')
            if k:ax.axhline(0,color=NOTE,lw=.9);ax.set_xlabel('X   →   前进    /   mm')
            else:ax.tick_params(labelbottom=False)
            ax.tick_params(labelsize=8)
    foot(f,'上排为沿高度方向的等比例投影，下排为 Y = 0 中线截面。双芯分别为 +44.20°、−152.41°，刚性件以叠加方式标出。','COMSOL  /  输入')
    export(f,'02_initial')
if __name__=='__main__':replay();seeds()
