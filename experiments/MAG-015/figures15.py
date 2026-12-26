"""Figures from measured trajectories, realized geometry, and timestamped predictions."""
from film import *
from surface import area_samples,surface_displacement
from judge import AUD
import matplotlib as mpl
mpl.use('Agg')
from matplotlib import pyplot as plt,font_manager as fm
from matplotlib.colors import LinearSegmentedColormap
fm.fontManager.addfont(font(14).path)
mpl.rcParams.update({'font.family':fm.FontProperties(fname=font(14).path).get_name(),'font.size':10.5,
    'axes.titlepad':9,'axes.titlecolor':INK,'text.color':INK,'axes.labelcolor':SLATE,'axes.edgecolor':'#c2cfd6',
    'xtick.color':SLATE,'ytick.color':SLATE,'axes.spines.top':False,'axes.spines.right':False,
    'axes.unicode_minus':False,'legend.frameon':False,'axes.axisbelow':True,'grid.color':'#dce6ec','grid.linewidth':.65})
METRICS=['推进量  (mm/周期)','侧倾均方  (rad²)','横漂均方  (mm²)','弱承载损失']
DIRS=dict(shell='外壳',cores='双芯',pcb='PCB',battery='电池')
COLORS=[INK,GOLD,TEAL,BLUE,RED]
def done(f,file,title):
    f.suptitle(title,ha='left',x=.015,fontsize=16,weight='bold')
    f.savefig(FIG/(file+'.png'),dpi=145,facecolor='white',bbox_inches='tight',pad_inches=.15)
    plt.close(f)
def impact():
    sc=Scene('S00','impact')
    render([('首次承载峰值',sc)],16,'COMSOL    /    第一次落地    48 ms','初始至当前').save(FIG/'landing.png')
    t=load(OUT/'tracks/impact.npz')
    f,ax=plt.subplots(2,2,figsize=(11.9,5.5),layout='constrained')
    a,b,c,d=ax.ravel()
    k=3*np.arange(len(t['J']))
    a.plot(k,t['ratio'],color=INK,lw=2)
    a.axhline(1,c=SLATE,ls='--',lw=.7)
    a.set(ylabel='总支撑力 / 重力')
    b.plot(k,t['J'][:,0],color=TEAL,lw=2,label='全域最小 J')
    b.plot(k,t['J'][:,2],color=INK,label='材料占比 ≥ 1% 的点')
    b.set(ylabel='形变行列式 J',ylim=(.68,1.1));b.legend(ncol=2,fontsize=9)
    for i,(lbl,col) in enumerate([('电池',GOLD),('PCB',BLUE)]):
        c.plot(k,1000*t['max_shape'][i],label=lbl,color=col,lw=2)
        d.plot(k,100*t['volume_change'][:,i],label=lbl,color=col,lw=2)
    c.set(ylabel='刚体拟合最大偏差  (μm)');c.legend(ncol=2)
    d.set(ylabel='相体积漂移绝对值  (%)');d.legend(ncol=2)
    for h in ax.ravel():
        h.set(xlim=(0,90),xticks=range(0,91,15),xlabel='时间  (ms)')
        h.axvline(48,c=RED,ls=':',lw=.9);h.grid(axis='y')
    done(f,'impact','S00   /   首次着地检查    ·    无磁场，3 ms 采样')
def screen_chart(rows):
    f,ax=plt.subplots(1,2,figsize=(10.7,3.8),layout='constrained')
    for r,col in zip(rows,[INK,BLUE,TEAL,GOLD,RED,'#68389e','#8a7050']):
        if not r['readable']:continue
        q=load(OUT/'screen'/(r['id']+'.npz'))['cm'][160:]
        for h,k in zip(ax,[0,2]):h.plot(np.arange(len(q))/40+4,q[:,k]-q[0,k],label=r['id'],color=col,lw=1.6)
    ax[0].legend(ncol=3,fontsize=8)
    for h,t in zip(ax,['累计纵向位移 (mm)','横向位移 (mm)']):
        h.set(xlabel='时间 (T)',xticks=range(4,9),ylabel=t);h.grid()
    done(f,'preselect','自研初筛   /   只用于选起点，独立于 COMSOL 验收')
def progress(steps):
    f,axes=plt.subplots(2,2,figsize=(12,6.8),layout='constrained')
    for i,(tag,q,pred) in enumerate(steps):
        for a,values in zip(axes.ravel(),[q['cycles'],q['per_cycle_roll'],q['drift'],q['per_cycle_weak']]):
            a.plot(range(5,9),values,lw=1.75,color=COLORS[i%5],marker='o',ms=4,label=tag)
    for h,lab in zip(axes.ravel(),['净推进  (mm)','侧倾绝对峰值  (°)','有符号横漂  (mm)','弱承载损失']):
        h.set(xlabel='周期编号',ylabel=lab,xticks=[5,6,7,8]);h.grid()
    axes[0,0].legend(fontsize=8,ncol=2)
    done(f,'cycles','COMSOL   /   第 0 步与各轮候选的逐周期实测')
    if len(steps)<2:return
    f,ax=plt.subplots(2,2,figsize=(12,6.7),layout='constrained')
    for k,h in enumerate(ax.ravel()):
        for i,(tag,q,pred) in enumerate(steps):
            v=q['values'][k]
            h.bar(i,v,color=COLORS[i%5],alpha=.83,width=.6,label='实测' if i==0 else None)
            if pred:h.scatter(i,pred['prediction'][k],marker='D',s=50,facecolors='white',edgecolors=RED,lw=1.7,zorder=5,label='预测' if i==1 else None)
        h.set(xticks=range(len(steps)),xticklabels=[t[0] for t in steps],ylabel=METRICS[k])
        h.tick_params(axis='x',labelsize=8.5);h.grid(axis='y')
        if k:h.axhline(read(ROOT/'protocol.json')['guard'][k],lw=1,c=RED,ls='--')
    ax[0,0].legend(ncol=2,loc='best')
    done(f,'steps','COMSOL   /   实测与事先预测    ·    风险红虚线为干预线')
def contributions(pred,dec):
    matrix=LinearSegmentedColormap.from_list('signed',[BLUE,'#f7f9fa',RED])
    rows=pred['candidates'];f,ax=plt.subplots(len(rows),1,figsize=(12.1,3.1*len(rows)+1),squeeze=False,layout='constrained')
    slopes=read(OUT/'plans'/f"R{pred['round']}_slopes.json")
    usable=np.asarray(slopes['usable'])
    for h,s,r in zip(ax[:,0],rows,dec['rows']):
        vals=np.array(s['contributions'])
        cols=np.c_[vals,vals.sum(1),r['actual'],r['forecast_residual']]
        z=cols/np.maximum(abs(cols).max(1,keepdims=True),1.e-12)
        h.imshow(z,cmap=matrix,vmin=-1,vmax=1,aspect='auto')
        for i,v in enumerate(cols):
            for j,x in enumerate(v):
                covered=j>=vals.shape[1] or (usable[i,j] and usable[0,j])
                h.text(j,i,f'{x:+.3g}' if covered else '未采用',ha='center',va='center',fontsize=10,color='white' if abs(z[i,j])>.68 else INK)
        h.axvline(vals.shape[1]-.5,lw=2,c='white')
        h.set(xticks=range(cols.shape[1]),xticklabels=[DIRS[t] for t in pred['axes']]+['预测合计','实测差','实测 − 预测'],
            yticks=range(4),yticklabels=METRICS)
        h.set_title(f"{r['id']}    /    修复后 RMS {s['rms']:.4f} mm",loc='left',fontsize=11)
    done(f,f"R{pred['round']}_credits",'实测方向上的带符号贡献    /    各行独立归一，红色增加、蓝色减小')
def change(pred):
    origin,a,_=restore(pred['base'])
    rows=pred['candidates']
    cmap=LinearSegmentedColormap.from_list('shift',[BLUE,'#e8eef2',RED])
    f,ax=plt.subplots(len(rows),2,figsize=(13,2.7*len(rows)+.9),squeeze=False,layout='constrained')
    for aa,r in zip(ax,rows):
        d,b,_=restore(r['name'])
        for j,h in enumerate(aa,1):
            for u,v in zip(a,b):
                p,w=area_samples(u);dv=surface_displacement(u,v,p)
                o=2 if j==1 else 1
                ix=np.argsort(p[:,o])
                line=h.scatter(p[ix,0],p[ix,j],c=dv[ix],s=6,edgecolors='none',vmin=-.10,vmax=.10,cmap=cmap)
            for d0,d1 in zip(surfaces(origin),surfaces(d)):
                for data,ls,col in [(d0,':',SLATE),(d1,'-',INK)]:
                    pts=data[:,[0,j]]
                    k=ConvexHull(pts).vertices;p=pts[np.r_[k,k[0]]]
                    h.plot(p[:,0],p[:,1],c=col,ls=ls,lw=1)
            h.set_aspect('equal');h.set_xlim(18,101);h.set_xlabel('X  (mm)')
            h.set_ylabel('Y  (mm)' if j==1 else 'Z  (mm)');h.set_title(r['name']+'    /    '+('侧视' if j==1 else '俯视'),fontsize=10)
    f.colorbar(line,ax=ax.ravel().tolist(),shrink=.85,label='表面外扩量 (mm)',extend='both')
    done(f,f"R{pred['round']}_geometry",'真实边界变化    /    色彩仅表示几何位移，器件虚线为更新前')
