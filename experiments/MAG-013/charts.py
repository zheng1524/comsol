from visual import *
import matplotlib as mpl
mpl.use('Agg')
from matplotlib import pyplot as plt
from matplotlib.font_manager import fontManager,FontProperties
from matplotlib.colors import TwoSlopeNorm
font_path=os.environ.get('MAG_FONT','C:/Windows/Fonts/msyh.ttc')
fontManager.addfont(font_path)
mpl.rcParams.update({'font.family':FontProperties(fname=font_path).get_name(),'axes.unicode_minus':False,
 'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#bbcbd1','axes.labelcolor':muted,
 'xtick.color':muted,'ytick.color':muted,'text.color':ink,'axes.titlecolor':ink,'figure.facecolor':paper,
 'axes.titleweight':'bold','axes.titlelocation':'left','axes.titlepad':11,'font.size':11,'legend.frameon':False})
palette=[ink,teal,coral,'#8e529b','#c07a10']
def storeplot(fig,file):
    fig.savefig(FIG/file,dpi=140,bbox_inches='tight',pad_inches=.27)
    plt.close(fig)
def traces(tags,key):
    fig,axs=plt.subplots(2,2,figsize=(14.5,7.2))
    for tag,col in zip(tags,palette):
        t=trajectory(tag);c=t['cm'][160:]
        z=c[:,2]-c[0,2]
        tilt=np.mean(np.deg2rad(t['roll'][160:])**2,axis=1)
        weak=np.maximum(0,.1-t['ratio'][160:320])**2
        for ax,a in zip(axs.flat,[c[:,0]-c[0,0],tilt,z*z,weak]):
            ax.plot(4+np.arange(len(a))/40,a,lw=1.8,color=col,label=short(tag),alpha=.91)
    for ax,title in zip(axs.flat,['累计推进  /  mm','两刚件侧倾角平方均值  /  rad²','横向质心偏移平方  /  mm²','弱承载瞬时损失  /  无量纲']):
        ax.set_title(title);ax.set_xticks(range(4,9),[str(i)+'T' for i in range(4,9)])
        ax.set_xlim(4,8);ax.set_axisbelow(True);ax.grid(color=gray,linewidth=.65);ax.locator_params(axis='y',nbins=5)
        ax.ticklabel_format(axis='y',style='plain',useOffset=False)
    fig.subplots_adjust(hspace=.47,wspace=.24)
    axs[0,0].legend(ncol=2,loc='upper left',fontsize=10)
    fig.suptitle(('双起点' if key=='bases' else key)+'   /   同相位逐帧比较     ·     4T 至 8T',x=.12,ha='left',y=1.01,fontsize=17,fontweight='bold')
    storeplot(fig,'curves'+key+'.png')

def atlas(tags,key):
    height=164+286*len(tags)
    im=Image.new('RGB',(1640,height),paper);d=ImageDraw.Draw(im)
    textat(d,(40,24),('双起点' if key=='bases' else key)+'    /    实际构型与计分窗底面承载',32,ink,True)
    textat(d,(40,80),'侧剖  Z = 0      红橙为磁芯，箭头为磁向，黄为电池，蓝灰为 PCB',19,muted)
    textat(d,(846,80),'底面  X–Z      蓝色越深表示平均支撑份额越大，白框为窗口',19,muted)
    for i,t in enumerate(tags):
        y=122+286*i;r=result(t)
        d.rectangle((27,y,1613,y+272),fill='white')
        a=read(path(t));g=a['geometry']
        txt='基准' if not a['parent'] else ('可接续' if read(OUT/'tests'/(t+'.json'))['eligible'] else '未入选')
        textat(d,(52,y+17),short(t)+'    '+txt,22,ink if txt!='未入选' else coral,True)
        textat(d,(390,y+19),'D  %.4f mm/周期'%r['outputs'][0],18,blue,True)
        textat(d,(846,y+19),'磁材体积  %.1f  /  %.1f mm³'%tuple(g['cores']),18,ink,True)
        textat(d,(1320,y+19),'横移  %+.3f mm'%r['total_side'],17,muted)
        section(d,t,(46,y+224),7.45)
        d.line((46,y+224,791,y+224),fill=gray,width=2)
        org=np.array([845,y+154]);sc=7.34
        def tr(p):return org+p*[sc,-sc]
        for a0 in lines(shape2(fields(t)[0],True),True):polygon(d,tr(a0),soft,teal,2)
        q=trajectory(t);v=q['patch'][160:320].sum(0);v/=v.sum()
        for j,k in np.argwhere(v>.0002):
            w=v[j,k]
            color=tuple(map(int,np.array([208,232,237])*(1-min(1,np.sqrt(w/.11)))+np.array([22,69,148])*min(1,np.sqrt(w/.11))))
            p=tr(np.array([(j+.5)*100/17,(k+.5)*6-12]))
            radius=min(19,2+17*np.sqrt(w/.11))
            d.ellipse([tuple(p-radius),tuple(p+radius)],fill=color)
        c=np.array(designs(t)['Q'][1])[[0,2]]
        d.rectangle([tuple(tr(c+[-3,4])),tuple(tr(c+[3,-4]))],outline='white',width=3)
        d.line((49,y+251,123.5,y+251),fill=ink,width=3)
        textat(d,(134,y+242),'10 mm',15,muted)
    textat(d,(41,height-34),'同一比例绘制。支撑圆按参考坐标 17 × 4 分区中心标注，部分圆心可在轮廓外。侧剖上的刚件按实际位置投影。',17,muted)
    im.save(FIG/('design'+key+'.png'))

def overlay(tag):
    plan=read(PLAN/(tag+'.json'));base=plan['base']
    z,b,_=data(base);fs=b.fields;other=fields(tag)
    # Compare the common projected propulsion gradient to implemented local movement.
    sp=Space(base,grads(base,['D']),plan['space']['keys'])
    direction=sp.b.move(sp.controls(sp.G[0]))
    fig,axs=plt.subplots(3,1,figsize=(13,8.2))
    for j,(f,v,u,ax) in enumerate(zip(fs,other,direction,axs)):
        p=edge(f);g=interp(u,p)/np.maximum(.2,interp(norm(f),p));m=surface_displacement(f,v,p)
        # One longitude sector per point. Plot the actual and predicted radial motion at the same sites.
        bands=np.arange(0,101,1.)
        def average(a,mask):
            total=np.histogram(p[mask,0],bands,weights=a[mask])[0];n=np.histogram(p[mask,0],bands)[0]
            return np.divide(total,n,out=np.full_like(total,np.nan,dtype=float),where=n>0)
        mask=interp(deriv(f)[1],p)>.12 if j==0 else np.ones(len(p),bool)
        a=average(g,mask);b1=average(m,mask)
        a*=max(1e-12,np.nanmax(abs(b1)))/max(1e-12,np.nanmax(abs(a)))
        x=bands[:-1]+.5
        ax.fill_between(x,0,a,color='#aad8cd',alpha=.8,label='推进梯度方向，按本行峰值缩放')
        ax.plot(x,b1,color=coral,lw=2,label='修复后实际有符号位移')
        ax.axhline(0,lw=.7,color=muted);ax.set_xlim(20,101)
        ax.set_ylabel('位移  /  mm');ax.grid(axis='x',color=gray,linewidth=.6)
        ax.set_title(['向下表面','磁芯 1','磁芯 2'][j],fontsize=12)
        if j==0:ax.legend(loc='upper left',ncol=2,fontsize=9)
    axs[-1].set_xlabel('参考 X  /  mm      每 1 mm 汇总表面交点，正值为外扩，负值为内收')
    fig.subplots_adjust(hspace=.53)
    fig.suptitle(short(base)+'   →   '+short(tag)+'      /      推进梯度与实际改形',x=.12,ha='left',y=.98,fontsize=17,fontweight='bold')
    storeplot(fig,tag+'.png')
def chart_group(tags):
    key=tags[0][-3:]
    traces(tags,key);atlas(tags,key);changes(tags,key);kymograph(tags,key)
    for t in tags[1:]:overlay(t)
    film([(t,t) for t in tags],'motion'+key+'.gif',key+'   /   ABS 同相位回放     ·     三维轨迹侧剖')
def changes(tags,key):
    """Equal XY and XZ scale. Colour signed zero-level movement, never amplify geometry."""
    from matplotlib.collections import LineCollection
    from matplotlib.colors import LinearSegmentedColormap,Normalize
    tr=tags[1:]
    if not tr:return
    fig,axs=plt.subplots(len(tr),2,figsize=(15,2.5*len(tr)+.9),squeeze=False)
    cm=LinearSegmentedColormap.from_list('shift',['#7e3b97','#c7a9d7','#ecf0ed','#80c3ac','#006352'])
    norm0=Normalize(-.12,.12)
    for row,t in enumerate(tr):
        parent=read(path(t))['parent']
        a,b=fields(parent),fields(t)
        ax,az=axs[row]
        for j,(f,v) in enumerate(zip(a,b)):
            for xy in lines(shape2(f)):
                p=np.column_stack([xy,np.zeros(len(xy))]);du=surface_displacement(f,v,p)
                ax.fill(xy[:,0],xy[:,1],color=['#f1f5f6','#e5e9eb','#e5e9eb'][j])
                ax.plot(xy[:,0],xy[:,1],color=muted,lw=4.1)
                coll=LineCollection(np.stack((xy[:-1],xy[1:]),axis=1),linewidths=3.45,cmap=cm,norm=norm0)
                coll.set_array(.5*(du[:-1]+du[1:]));ax.add_collection(coll)
        p=edge(a[0]);p=p[interp(deriv(a[0])[1],p)>.12]
        val=surface_displacement(a[0],b[0],p)
        order=np.argsort(-p[:,1])
        az.scatter(p[order,0],p[order,2],c=val[order],s=11,cmap=cm,norm=norm0,linewidths=0,marker='s')
        for xz in lines(shape2(a[0],True),True):az.plot(*xz.T,color=muted,lw=.7)
        c=np.array(designs(t)['Q'][1])
        az.add_patch(mpl.patches.Rectangle((c[0]-3,c[2]-4),6,8,fc='none',ec=ink,lw=1.2,ls='--'))
        for yy,lim,st in [(ax,(-3,21),'中剖面'),(az,(-12.5,12.5),'朝下表面')]:
            yy.set_title(short(t)+'    '+st,fontsize=11,pad=6)
            yy.set_aspect('equal');yy.set_xlim(18,102);yy.set_ylim(*lim)
            yy.set_facecolor('white');yy.tick_params(labelsize=8);yy.set_xticks(range(20,101,10))
    fig.subplots_adjust(hspace=.53,wspace=.13,bottom=.16,top=.89)
    cax=fig.add_axes([.32,.055,.39,.022])
    fig.colorbar(mpl.cm.ScalarMappable(norm=norm0,cmap=cm),orientation='horizontal',cax=cax,extend='both')
    fig.text(.13,.057,'紫色内收   /   绿色外扩',ha='left',fontsize=10)
    fig.text(.88,.057,'相对父件位移  /  mm',ha='right',fontsize=10)
    fig.suptitle(key+'  /  原始边界上的有符号改形     ·     轮廓等比例，颜色表示边界位移',x=.12,ha='left',y=.98,fontsize=16,fontweight='bold')
    storeplot(fig,'change'+key+'.png')

def kymograph(tags,key):
    fig,axs=plt.subplots(len(tags),2,figsize=(14.5,2.05*len(tags)+1),squeeze=False)
    for row,t in enumerate(tags):
        q=trajectory(t);v=q['patch'][160:320].sum(2)
        load=v/((q['mass'].sum()+q['mb'].sum())*G0)
        speed=q['slip_load'][160:320,:,:,0].sum(2)*1000/np.maximum(v,1e-12)
        speed[load<.005]=np.nan
        args=dict(origin='lower',extent=(4,8,0,100),aspect='auto',interpolation='nearest')
        p=axs[row,0].imshow(load.T,vmin=0,vmax=1.1,cmap='Blues',**args)
        a=axs[row,1].imshow(speed.T,vmin=-30,vmax=30,cmap='RdBu_r',**args)
        for ax in axs[row]:
            for cycle in range(4,8):
                ax.axvspan(cycle+.5,cycle+.75,color='#e2af3d',alpha=.12)
            ax.set_yticks([0,50,100]);ax.set_ylabel(short(t),fontsize=10)
            ax.set_xticks(range(4,9),[str(i)+'T' for i in range(4,9)])
            ax.tick_params(labelsize=9)
    axs[0,0].set_title('分区法向力  /  体重',fontsize=13)
    axs[0,1].set_title('受载点纵向滑速  /  mm/s',fontsize=13)
    fig.subplots_adjust(hspace=.35,wspace=.17,top=.88,bottom=.13)
    for x,m in [(.17,p),(.59,a)]:fig.colorbar(m,cax=fig.add_axes([x,.049,.25,.017]),orientation='horizontal',extend='both' if x>.3 else 'max')
    fig.suptitle(key+'   /   纵轴为参考 X（mm）    ·    浅金带标出每周期第三段，右图蓝色为向后滑动',ha='left',x=.12,y=.99,fontsize=15,fontweight='bold')
    storeplot(fig,'phase'+key+'.png')
