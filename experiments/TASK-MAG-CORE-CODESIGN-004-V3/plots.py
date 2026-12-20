"""Static, world-coordinate scientific figures. Uses the original Q2 outputs."""
import os
from native import OUT,HOME,LOC,put,read,np
os.environ['MPLCONFIGDIR']=str(LOC/'mpl')
import matplotlib as mpl
mpl.use('Agg')
from matplotlib import pyplot as plt
from matplotlib.collections import PolyCollection
from matplotlib.patches import Rectangle
from geometry import parts,shape,limits
from tables import core_rows,csvfile
mpl.rcParams.update({'font.sans-serif':['Microsoft YaHei','SimHei','DejaVu Sans'],'axes.unicode_minus':False,
 'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#91a2ad','axes.labelcolor':'#385364',
 'axes.titlelocation':'left','axes.titlesize':11,'xtick.labelsize':8,'ytick.labelsize':8,'font.size':10,
 'text.color':'#173748','lines.linewidth':1.35,'axes.grid':False,'savefig.dpi':155})
COL=['#bfdfdc','#344b65','#9b8057','#cf5f36','#bb483b','#e08441']
INK='#14394b';TEAL='#027b79'
groups={'P':'#315a8b','A':'#b86325','O':'#00816e'}
figs=OUT/'figures'
def save(fig,path):
    path.parent.mkdir(exist_ok=True,parents=True)
    fig.savefig(path,bbox_inches='tight',pad_inches=.17,facecolor='white')
    plt.close(fig)
def axis(ax,xlim=(-1,25),ylim=(-.6,7.6)):
    ax.set(xlim=xlim,ylim=ylim,aspect='equal')
    ax.axhline(0,color='#6f838c',lw=.65)
def cross(ax,d):
    x=np.linspace(0,24,601)
    b,t,w=shape(d['z'],x)
    ax.fill_between(x,b,t,color=COL[0],edgecolor=TEAL,linewidth=.85)
    for j,l,r,fn in parts(d):
        xx=np.linspace(l,r,301)
        ax.fill_between(xx,*fn(xx),color=COL[j-1],linewidth=0)
        if j<4:continue
        i=j-4;ang=np.pi*d['n'][i]/12
        center=np.array([d['x'][i],d['y'][i]])
        vec=np.array([np.cos(ang),np.sin(ang)])*.72
        ax.annotate('',xy=center+vec,xytext=center-vec,arrowprops=dict(arrowstyle='-|>',color='white',
                    mutation_scale=10,lw=1.4,shrinkA=0,shrinkB=0))
        ax.text(center[0],7.05,f'{d["n"][i]*15}°',ha='center',va='center',fontsize=8)
    axis(ax)
def assembly(plans):
    fig,axes=plt.subplots(3,3,figsize=(14,6.4),layout='constrained')
    fig.suptitle('同一工装下的装配剖面    /    参考坐标，单位 mm，箭头为整件参考磁向',x=.02,ha='left',fontsize=15)
    for i,p in enumerate(plans):
        for j,d in enumerate((p['reference'],dict(p['after'],n=[0]*(i+1)),p['after'])):
            ax=axes[i,j]; cross(ax,d)
            if not j:ax.set_ylabel(f'{i+1} 芯   Y')
            if not i:ax.set_title(['R    原布局','P    投影布局，同向','O    投影布局，学习角'][j])
            if i==2:ax.set_xlabel('X (mm)')
    save(fig,figs/'layouts.png')
def tooling(plan):
    folder=HOME/'manufacturing';folder.mkdir(exist_ok=True)
    plans=plan['plans'];d=plans[0]['after']; z=d['z']
    x=np.linspace(0,24,1201)
    b,t,w=shape(z,x)
    csvfile('body_mm.csv',[dict(X=i,bottom=y,top=j,width=k) for i,y,j,k in zip(x,b,t,w)],folder=folder)
    xx=np.linspace(-8.64,8.64,1729)
    lo,hi=limits(dict(d,x=[0],y=[0]),0,xx)
    csvfile('slot_mm.csv',[dict(X=i,Ymin=y,Ymax=j,Zmin=-1.5,Zmax=1.5) for i,y,j in zip(xx,lo,hi)],folder=folder)
    csvfile('placements.csv',[r for p in plans for r in core_rows('O-K'+str(p['k']),p['after'])],folder=folder)
    put(folder/'distances.json',{str(p['k']):p['clearance'] for p in plans})
    fig=plt.figure(figsize=(13.2,9.4),layout='constrained')
    fig.suptitle('共用两半模与逐件装配    /    参考尺寸 mm    ·    待工艺验证',ha='left',x=.02,fontsize=16)
    g=fig.add_gridspec(3,3,height_ratios=[1,1,1.35],width_ratios=[1.1,1.1,.92])
    ax=fig.add_subplot(g[0,:2]);cross(ax,plans[-1]['after']);ax.set_title('01   正视  X–Y    |    机长 24，电池与 PCB 固定');ax.set_ylabel('Y')
    ax=fig.add_subplot(g[1,:2]);ax.fill_between(x,-w/2,w/2,color=COL[0],edgecolor=TEAL)
    for j,l,r,fn in parts(plans[-1]['after']):
        ax.add_patch(Rectangle((l,-1.5),r-l,3,facecolor=COL[j-1],alpha=.93))
    axis(ax,(-1,25),(-3.4,3.4));ax.set_title('02   俯视  X–Z    |    芯与模块共用 ±1.50，纯胶包边'); ax.set_ylabel('Z')
    ax=fig.add_subplot(g[0,2]);i=len(x)//2
    ax.add_patch(Rectangle((-w[i]/2,b[i]),w[i],t[i]-b[i],fc=COL[0],ec=TEAL))
    ax.axvline(0,color=INK,ls='--');ax.axvline(-1.5,color='#b4622e',ls=':')
    axis(ax,(-4,4),(-.6,8));ax.set_title('03   侧剖  Z–Y   /   X=12');ax.set_xlabel(f'宽 {w[i]:.3f}    高 {t[i]-b[i]:.3f}')
    ax=fig.add_subplot(g[1,2])
    for j,l,r,fn in parts(plans[-1]['after']):
        ax.add_patch(Rectangle((l,-1.5),r-l,3,fc=COL[j-1]))
    ax.fill_between(x,-w/2-3.4,-1.5-3.4,color=TEAL)
    ax.fill_between(x,3,3+w/2,color=COL[0],edgecolor=TEAL)
    for y in (-4.9,3):ax.axhline(y,color=INK,ls=':',lw=.8)
    ax.annotate('Z=0 分型',xy=(12,3),xytext=(1,7.5),arrowprops=dict(arrowstyle='->'))
    ax.annotate('预浇至 -1.50',xy=(10,-4.9),xytext=(1,-8),arrowprops=dict(arrowstyle='->'))
    axis(ax,(-1,25),(-9,9));ax.set_title('04   沿 Z 爆炸，抽夹具后合模')
    ax=fig.add_subplot(g[2,:2])
    ax.fill_between(xx,lo,hi,color=COL[0],edgecolor=TEAL)
    for sign in (-1,1):
        stop=sign*d['L'][0]/2
        ax.add_patch(Rectangle((stop-(.45 if sign<0 else 0),-1.48),.45,2.96,color=INK))
        ax.annotate('锁止 + 端封',xy=(stop,1.35),xytext=(sign*6,2.8),ha='center',arrowprops=dict(arrowstyle='->'))
    ax.axvline(0,ls=':',color=INK)
    ax.set_title('05   通用单槽  X–Y    |    对称双挡块，每侧 0.05 一格，中心轮廓固定 ±1')
    axis(ax,(-10,10),(-3.4,3.7));ax.set_xlabel('挡块限位距轴 1.38–8.64，沿 +Z 脱模，图示单芯锁止位置')
    ax=fig.add_subplot(g[2,2],projection='polar')
    ax.set_xticks(np.arange(24)*np.pi/12,[str(i*15)+'°' if i%2==0 else '' for i in range(24)])
    ax.set_yticks([]);ax.set_ylim(0,1)
    for angle in range(24):
        a=angle*np.pi/12
        ax.plot([a,a],[.86,1],color=TEAL)
    ax.annotate('',xy=(0,.85),xytext=(0,0),arrowprops=dict(arrowstyle='-|>',color=COL[3],lw=2))
    ax.set_title('06   逐芯分度  15°   /   +X 起算',pad=19)
    save(fig,folder/'drawing.png')
    fig,axes=plt.subplots(3,1,figsize=(10.3,9),layout='constrained')
    fig.suptitle('共用 XY 滑座    /    顶视装配与退出路径，沿 Z 顺序放入',x=.02,ha='left',fontsize=15)
    for ax,p in zip(axes,plans):
        d=p['after'];cross(ax,d)
        ax.set_ylim(-1,9.5);ax.axhline(8.4,color=INK,lw=3)
        for i,(X,Y) in enumerate(zip(d['x'],d['y'])):
            ax.add_patch(Rectangle((X-.4,8.05),.8,.7,color=TEAL))
            ax.plot([X,X],[8.,Y],ls=':',color=INK)
            ax.text(X,8.9,f'#{i+1} ({X:.1f}, {Y:.2f})',ha='center',fontsize=8)
        ax.set_ylabel('Y (mm)');ax.set_xlabel('X 滑轨 0.10 mm   /   Y 滑座 0.05 mm   /   插入 −Z，退出 +Z')
    save(fig,folder/'fixture.png')
    put(folder/'README.md',"""# 一套可复用工装，待工艺验证

[尺寸与分型图](drawing.png) · [滑座图](fixture.png) · [坐标、挡块和充磁](placements.csv) · [最小间距及见证点](distances.json)

- 一副本体模含上下两半，Z=0 分型。body_mm.csv 的 X、底、顶、宽和 geometry.shape 唯一确定截面。入口选 X=0 端并预留补胶通道，X=24 端及两端上翘高点留排气路径，浇口和排气尺寸待工艺试验。沿 ±Z 拆模，无横向内扣。
- 一块模板仅开一槽，slot_mm.csv 给固定毫米轮廓，宽 3。两片平挡块按表对称置入直边区，每侧 0.05 mm 分度，各配一处压紧锁和端面弹性密封，在 1.38 与 8.64 mm 处限位。最短直边余量仅 0.38 mm，须先验证密封、加工精度和脱模。依次成型、沿 +Z 取出、编号。无切割补胶或磁桥。
- 一套可调夹具，单条 X 基准轨、一个带 Y 调节的复用滑座、一件可移除定位头、一个 24 档分度盘。每件装配前按 +X 零线独立设磁向，双面标注芯号和箭头，回装仍按几何轴。不得旋转已安装实体来改磁向。
- 每台先预浇至 Z=−1.50，依次电池、PCB、从左到右各芯。每件保持表中 XY，中心从 Z>4 沿 −Z 平移至 0，预固定后同路沿 +Z 退出定位头，再移动滑座。各零件投影分离，侧覆胶和胶桥见 distances.json。最差侵蚀扣 0.20 mm，Z 项为 XZ 坐标，端面项给左右边界 X，其他为 XY。仅核对理想零件扫掠，定位头外形、磁吸斥窜位、标记误装、实际夹持力、胶体收缩、浇口、困气及黏结均须工艺验证。取下干涉件后合模补胶。
""")

def dynamics(tab):
    # Same world limits for every phase and every robot. No automatic recentering.
    docs={}
    low=np.array([-.8,-.45]);high=np.array([24.8,7.6])
    for k in (1,2,3):
        for letter in 'PAO':
            key=f'{letter}-K{k}';row=tab.get(key,{})
            if 'trace' not in row:continue
            with np.load(OUT/'compressed'/row['trace']) as h:
                docs[key]={c:h[c] for c in h.files}
            a=docs[key]
            xy=a['nodes']+a['uv4']
            low=np.minimum(low,xy.min(axis=(0,1))-.4);high=np.maximum(high,xy.max(axis=(0,1))+.4)
    if not docs:return
    for k in (1,2,3):
        names=[f'{L}-K{k}' for L in 'PAO' if L!='A' or k>1]
        fig,axes=plt.subplots(len(names),4,figsize=(14,1.9*len(names)+.85),layout='constrained')
        fig.suptitle(f'{k} 芯    /    最后一个周期，真实变形 ×1，世界坐标 mm',x=.02,fontsize=15,ha='left')
        for i,key in enumerate(names):
            for j,ax in enumerate(axes[i]):
                if i==0:ax.set_title(f'{j*90}°    t = {(.84+.03*j):.2f} s')
                if j==0:ax.set_ylabel(key)
                axis(ax,(low[0],high[0]),(low[1],high[1]))
                if key not in docs:
                    ax.text(4,3,'无可用轨迹');continue
                a=docs[key]
                xy=a['nodes']+a['uv4'][j]
                polys=xy[a['ids9'][:,[0,1,2,5,8,7,6,3]]]
                colors=[COL[c-1] for c in a['id']]
                ax.add_collection(PolyCollection(polys,facecolors=colors,edgecolors=colors,linewidths=.4))
                if tab[key]['state']!='ok':ax.text(.5,6.8,tab[key]['state'],color='darkred')
        save(fig,figs/f'phases-k{k}.png')
        fig,axes=plt.subplots(3,2,figsize=(12,8.5),layout='constrained',sharex=True)
        fig.suptitle(f'{k} 芯    /    计分窗的步进与接触',ha='left',x=.02,fontsize=15)
        for key in names:
            if key not in docs: continue
            a=docs[key];c=groups[key[0]]
            ix=slice(240,None)
            x=a['cm'][ix,0];t=a['t'][ix]/.12; f=a['contact'][ix]
            dx=np.diff(x,prepend=x[0])
            curves=[[x],[np.cumsum(dx.clip(0)),np.cumsum((-dx).clip(0))],
                    [1e3*f[:,5]/np.maximum(1e-8,f[:,0]+f[:,1])],[a['kappa'][ix]],
                    [1000*f[:,0],1000*f[:,1]],[a['arch'][ix]]]
            for ax,traces in zip(axes.flat,curves):
                for h,y in enumerate(traces):ax.plot(t,y,color=c,ls='--' if h else '-',label=key if not h else None)
        for ax,label in zip(axes.flat,['质心 X (mm)','累计前行 / 回滑虚线 (mm)','压力加权滑速 (mm/s)','峰值曲率模 (1/mm)','左 / 右虚线支撑 (mN)','中线高差 (mm)']):
            ax.set_title(label);ax.grid(color='#e2eaed',lw=.55);ax.set_xticks(range(4,9))
        if axes[0,0].lines:axes[0,0].legend(ncols=3,fontsize=8)
        for ax in axes[-1]:ax.set_xlabel('周期 t/T')
        save(fig,figs/f'traces-k{k}.png')
def checks_figure(tab):
    fig,axes=plt.subplots(1,3,figsize=(12,3.2),layout='constrained')
    fig.suptitle('三项物理检查    /    COMSOL 原始读数',ha='left',x=.02,fontsize=14)
    for i,ax in enumerate(axes):
        r=tab.get(f'CTRL-P{i+1}',{})
        if 'trace' not in r:continue
        with np.load(OUT/'compressed'/r['trace']) as a:
            t=a['t']
            if i==0:
                ax.plot(t*1e3,t*5.9424e-7*1e9,color=COL[3],label='理论冲量矩')
                ax.plot(t*1e3,a['resultants'][:,6]*1e9,ls='--',color=INK,label='回读角动量')
                ax.set(xlabel='时间 (ms)',ylabel='角动量 (nN·m·s)');ax.legend(fontsize=8)
            if i==1:
                ax.plot(t/.12,a['contact'][:,:2].sum(axis=1)/(a['resultants'][:,1]*9.81),color=TEAL)
                ax.axhline(1,color=INK,lw=.6,ls='--')
                ax.set(xlabel='周期 t/T',ylabel='支撑 / 自重')
            if i==2:
                ax.plot(t/.12,(a['cm'][:,0]-a['cm'][0,0])*1e6,color=TEAL)
                ax.axhline(10,color=COL[3],ls='--');ax.axhline(-10,color=COL[3],ls='--')
                ax.set(xlabel='周期 t/T',ylabel='相对初始质心 ΔX (nm)')
            ax.set_title(['P1    自由磁芯','P2    无场沉降','P3    无摩擦双芯'][i])
    save(fig,figs/'controls.png')
