"""Measured partial-cycle timing and changes on true contours. All angles and shifts 1:1."""
from diagnostics import *
import visual as vis
from visual import FIG,ink,blue,teal,coral,ochre,steel,muted,short
import matplotlib as mpl
mpl.use('Agg')
from matplotlib import pyplot as plt,font_manager as fm
from matplotlib.collections import LineCollection
fn=os.environ.get('MAG_FONT','C:/Windows/Fonts/msyh.ttc')
fm.fontManager.addfont(fn)
mpl.rcParams.update({'font.family':fm.FontProperties(fname=fn).get_name(),'font.size':11,
    'axes.titlepad':10,'axes.titlecolor':ink,'text.color':ink,'axes.labelcolor':muted,'axes.edgecolor':'#c2cfd6',
    'xtick.color':muted,'ytick.color':muted,'axes.spines.top':False,'axes.spines.right':False,
    'axes.unicode_minus':False,'legend.frameon':False,'axes.axisbelow':True,'grid.color':'#dce6ec','grid.linewidth':.65})
def finish(f,name,title):
    f.suptitle(title,ha='left',x=.018,color=ink,fontsize=17,weight='bold')
    f.savefig(FIG/(name+'.png'),dpi=140,facecolor='white',bbox_inches='tight',pad_inches=.16);plt.close(f)
def discovery():
    d=read(C/'source.json');q=load(C/'series.npz');m=load(C/'model.npz')
    f,a=plt.subplots(2,2,figsize=(12.8,7.6),layout='constrained')
    ax=a[0,0];t=np.arange(40)*3
    im=ax.pcolormesh(t,q['x'],q['load'],cmap='YlGnBu',shading='nearest')
    ax.set(title='①   019 全部节点沿 X 汇总的法向载荷',ylabel='参考 X  (mm)',xlabel='周期内时间  (ms)')
    f.colorbar(im,ax=ax,label='mN',shrink=.78)
    ax=a[0,1]
    im=ax.pcolormesh(t,np.arange(1,8),m['U'],cmap='RdBu_r',shading='nearest',vmin=-.65,vmax=.65)
    ax.invert_yaxis();ax.set(title='②   前两周期提取的时间模式',xlabel='周期内时间  (ms)',ylabel='模式编号')
    f.colorbar(im,ax=ax,label='单位向量',shrink=.78)
    ax=a[1,0];p=np.arange(7)
    single=[100*v['single_c']**2 for v in d['ablation']];drop=[100*v['without_E'] for v in d['ablation']]
    ax.bar(p-.18,single,.36,color=teal,label='各自单用')
    ax.bar(p+.18,drop,.36,color='#99b6d3',label='删除这一项')
    ax.axhline(d['early_fit']**2*100,color=coral,ls='--',label='完整组合')
    ax.set(xticks=p,xticklabels=p+1,ylabel='覆盖率 E  (%)',xlabel='模式编号',ylim=(0,117),title='③   同一源件上拆解组合贡献')
    ax.legend(ncol=3,loc='upper center',fontsize=10);ax.grid(axis='y')
    ax=a[1,1]
    z=q['feature']@(m['a']/m['scale'])
    ax.axhline(0,color=muted,lw=.8)
    ax.bar(q['x'],z,width=2.35,color=np.where(z>0,teal,coral))
    ax.set(title='④   冻结系数加权后的节点响应',ylabel='组合权重沿截面之和',xlabel='参考 X  (mm)');ax.grid(axis='y')
    finish(f,'discovery','从反复出现的承载时序，到一个协同动作     /     019')
    rows=read(C/'score.json')['rows']
    f,ax=plt.subplots(3,2,figsize=(12.8,8.6),width_ratios=[2.7,1],layout='constrained')
    parts=[]
    for j,tag in enumerate([SRC,A,TGT]):
        here={r['method']:r for r in rows if r['parent']==tag}
        for k,r in here.items():
            y=np.array(r['profile'])
            parts.append(dict(id=tag,method=k,before45=y[X<45].sum(),x45_75=y[(X>=45)&(X<75)].sum(),after75=y[X>=75].sum()))
        for k,c,l,ls in [('M0',steel,'旧方向','--'),('M3',ink,'当地梯度','-'),('M2',teal if j<2 else coral,'冻结组合','-')]:
            r=here[k];y=r['profile'];xx=r['x_add']
            ax[j,0].plot(X,y,ls,color=c,lw=1.35 if k=='M0' else 2.3,label=l)
            if k!='M0':ax[j,0].scatter(xx,max(y),color=c,s=35,zorder=6)
        ax[j,0].axhline(0,color=steel,lw=.55)
        ax[j,0].set(xlim=(18,101),ylim=(-.51,.56),ylabel='占据体积导数',title=f"{short(tag)}      加料峰   预测 {here['M2']['x_add']:.1f} mm     当地 {here['M3']['x_add']:.1f} mm")
        ax[j,0].grid()
        if j==0:ax[j,0].legend(loc='lower right',fontsize=9,ncol=3)
        b=ax[j,1];p=np.arange(3)
        v=[here[k]['E']*100 for k in ['M0','M1','M2']]
        bars=b.barh(p,v,color=['#8ca7b6','#bacbd2',teal if j<2 else coral],height=.59)
        b.set(xlim=(0,122),yticks=p,yticklabels=['M0 旧方向','M1 空间场','M2 组合'],xticks=[0,25,50,75,100])
        b.invert_yaxis();b.bar_label(bars,fmt='%.1f%%',padding=4);b.grid(axis='x')
        if j==0:b.set_title('身体全方向覆盖率')
    ax[2,0].set_xlabel('参考 X  (mm)     正值加料，负值减料');ax[2,1].set_xlabel('覆盖率 E  (%)')
    table('regions',parts)
    finish(f,'transfer','纵向定位     /     同一组合在 037 漏掉了后段的加料区')
if __name__=='__main__':discovery()

def contours(ax,parent,tag,limit=.065):
    z,first=fields(parent);_,after=fields(tag)
    for j,(base,new) in enumerate(zip(first,after)):
        for arr in vis.lines(vis.shape2(base)):
            xy=np.c_[arr,np.zeros(len(arr))]
            delta=surface_displacement(base,new,xy)
            ax.fill(*arr.T,color=('#eef4f5','#dfe9ef','#dde8ed')[j])
            ax.plot(*arr.T,color=steel,lw=4)
            line=LineCollection(np.stack((arr[:-1],arr[1:]),1),cmap='RdBu_r',norm=mpl.colors.Normalize(-limit,limit))
            line.set_array(500*(delta[1:]+delta[:-1])/1000);line.set_linewidth(3.25);line.set_capstyle('round')
            ax.add_collection(line)
    for k,(x,y,_) in enumerate(z['Q']):
        a,b=(9,2) if k else (5,1.25)
        ax.add_patch(mpl.patches.Rectangle((x-a,y-b),2*a,2*b,color=steel if k else '#dda23c'))
        if k:ax.plot([x-3,x+3],[y-b,y-b],color='white',lw=1)
    ax.set(xlim=(20,102),ylim=(0,18),yticks=[0,9,18],aspect='equal',ylabel='Y  (mm)')
    ax.grid();return line
def maps(tags):
    f,ax=plt.subplots(len(tags),1,figsize=(11,2.66*len(tags)+1.15),layout='constrained',squeeze=False)
    for t,a in zip(tags,ax[:,0]):
        p=read(PLAN/(t+'.json'))
        line=contours(a,p['parent'],t,.10)
        a.set_title(f"{short(p['parent'])}   →   {short(t)}         RMS {1000*p['rms']:.2f} μm       峰值 {1000*p['peak']:.1f} μm",loc='left',fontsize=12)
    a.set_xlabel('参考 X  (mm)')
    f.colorbar(line,ax=ax.ravel().tolist(),fraction=.04,shrink=.75,label='边界变化  (mm)     蓝色内收    红色外扩')
    finish(f,'boundaries','真实中剖面   /   在各自父件的边界上标出修复后位移，空间比例 1×')


def traces(tags,label,title):
    f,axes=plt.subplots(2,2,figsize=(12.7,7.15),layout='constrained')
    a,b,c,d=axes.ravel()
    col=[ink,coral,teal,blue,ochre,'#8552a0']
    for j,t in enumerate(tags):
        r=trajectory(t);x=r['cm'][160:]-r['cm'][160]
        k=np.arange(161)/40+4
        a.plot(k,x[:,0],c=col[j],lw=1.65,label=short(t))
        b.plot(k,x[:,2],c=col[j],lw=1.65)
        c.plot(np.arange(40)*3,r['ratio'][160:320].reshape(4,40).mean(0),c=col[j],lw=1.75)
        y=np.diff(x[::10,0]).reshape(4,4).mean(0)
        d.bar(np.arange(4)+(j-(len(tags)-1)/2)*.8/len(tags),y,.78/len(tags),color=col[j])
    for ax in [a,b,c,d]:ax.grid(axis='y')
    a.set(title='累计净推进  (mm)',xlabel='时间  (T)',xticks=range(4,9));a.legend(ncol=2,fontsize=9,loc='upper left')
    b.set(title='横向漂移  (mm)',xlabel='时间  (T)',xticks=range(4,9))
    c.set(title='平均承载比   N / Mg',xlabel='周期内时间  (ms)');c.axhline(.1,color=muted,ls='--',lw=.8)
    d.set(title='四个时段各自贡献的净位移  (mm)',xticks=range(4),xticklabels=['0–30','30–60','60–90','90–120'],xlabel='周期内时间  (ms)')
    d.axhline(0,color=muted,lw=.7)
    finish(f,label,title)
def pairing(curves):
    others=[t for t in curves if t not in (SRC,A)]
    f,ax=plt.subplots(3,1,figsize=(11,7.8),height_ratios=[1,.92,.85],layout='constrained')
    line=contours(ax[0],SRC,A,.18)
    ax[0].set_title('019 → 019 A    原始中剖面上的边界变化  (mm)    空间比例 1×',fontsize=12)
    f.colorbar(line,ax=ax[0],fraction=.04,pad=.02,label='内收 / 外扩')
    k=np.arange(161)/40+4
    for t,q in curves.items():
        r=t.endswith('_A')
        prefix='自研' if t in (SRC,A) else 'COMSOL 1 ms' if t.startswith(('standard','recheck')) else 'COMSOL 0.5 ms'
        col=teal if r else ink
        style='-' if t in (SRC,A) else '--' if t.startswith(('standard','recheck')) else ':'
        ax[1].plot(k,q[0],color=col,ls=style,lw=1.8,label=prefix+(' · 019 A' if r else ' · 019'))
        z=q[1].reshape(4,40);n=np.isfinite(z).sum(0);y=np.nansum(z,axis=0)/np.maximum(n,1)
        y[n==0]=np.nan
        ax[2].plot(np.arange(40)*3,y,color=col,ls=style,lw=1.65)
    ax[1].set(ylabel='累计净推进  (mm)',xlabel='时间  (T)',xticks=range(4,9))
    ax[1].legend(ncol=2,fontsize=9,loc='upper left')
    ax[2].set(ylabel='X < 50 mm 支撑份额',ylim=(-.05,1.05),xlabel='周期内时间  (ms)    未达 1% 体重时略去')
    ax[2].axhline(.5,c=muted,lw=.7,ls='--')
    for a in ax[1:]:a.grid()
    finish(f,'pair','配对核查    /    '+('自研与独立弱式对照' if others else '几何输入及自研运动基线'))

