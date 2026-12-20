"""Data graphics for the accepted campaign. All primary plots use the saved observations."""
import numpy as np
from pathlib import Path
from native import OUT,HOME,read
from plots import plt,Rectangle,save,figs
from matplotlib.lines import Line2D
from matplotlib.patches import FancyArrowPatch
from matplotlib.colors import ListedColormap

INK='#102F42';LIGHT='#E3EBED';MUTED='#4D6879';ORANGE='#C05424';GREEN='#007865';BLUE='#366591'
MFG=HOME/'manufacturing'
COL={'A':ORANGE,'O':GREEN,'P':BLUE,'R':'#738B97'}
def frame(ax):
    ax.spines[['left','bottom','top','right']].set_visible(False)
    ax.tick_params(length=0,pad=7,labelsize=10,colors=MUTED)
    ax.set_axisbelow(True)
def headline(fig,title,subtitle):
    fig.text(.045,.949,title,fontsize=20,color=INK,weight='bold',va='top')
    fig.text(.045,.884,subtitle,fontsize=11,color=MUTED,va='top')
def overview(tab,diffs):
    fig=plt.figure(figsize=(13.4,8.5))
    headline(fig,'逐芯调角让三条路线由后退转为前进，交替充磁在双芯和三芯中更快',
             '统一工装   /   名义摩擦系数 0.35   /   为便于阅读，图中步长换算成 µm/周期，1 µm = 0.001 mm')
    ax=fig.add_axes([.133,.142,.388,.609])
    frame(ax);ax.grid(axis='x',color=LIGHT)
    ax.axvline(0,color=INK,lw=.9)
    ax.set_title('01   共用模具的有符号步长',weight='bold',pad=21,fontsize=13)
    y=[];labels=[]
    for k in (1,2,3):
        for i,key in enumerate('RPAO'):
            if k==1 and key=='A':continue
            pos=13.2-(k-1)*4.8-i
            name=f'{key}-K{k}';value=tab[name]['S']*1000
            ax.barh(pos,value,height=.58,color=COL[key])
            ax.text(value+(.038 if value>=0 else -.038),pos,f'{value:+.3f}',color=INK,
                    ha='left' if value>=0 else 'right',fontsize=9,va='center')
            y.append(pos);labels.append(f'{k} 芯    '+{'R':'R 参考','P':'P 同向','A':'A 交替','O':'O 学习'}[key])
    for h in [4.55,9.35]:ax.axhline(h,color=LIGHT,lw=.8)
    ax.set(yticks=y,yticklabels=labels,xlim=(-1.36,1.73),ylim=(-.1,14),xticks=[-1,-.5,0,.5,1,1.5])
    bx=fig.add_axes([.681,.47,.276,.281])
    frame(bx);bx.set_title('02   优化角 O 相对同向 P 的增量',weight='bold',pad=21,fontsize=13)
    bx.grid(axis='x',color=LIGHT)
    for idx,k in enumerate([3,2,1]):
        r=next(q for q in diffs if q['left']==f'O-K{k}' and q['right']==f'P-K{k}')
        z=np.array([r['d0'],r['dt'],r['dh']])*1e3
        bx.plot([min(z),max(z)],[idx]*2,color='#B1BFC6',lw=3,zorder=1)
        for j,(color,marker) in enumerate([(INK,'o'),(ORANGE,'|'),(GREEN,'D')]):
            bx.scatter(z[j],idx,color=color,marker=marker,s=[72,195,46][j],zorder=3,linewidth=2.2 if j==1 else .6)
        bx.text(1.623,idx,f'{z[0]:+.3f}',ha='right',va='center',fontsize=10,color=INK)
    bx.set(xlim=(1.31,1.627),ylim=(-.45,2.45),yticks=range(3),yticklabels=['3 芯','2 芯','1 芯'],xticks=[1.35,1.4,1.45,1.5])
    bx.legend(handles=[Line2D([],[],ls='None',marker=mk,color=c,label=lab,ms=8) for mk,c,lab in
       [('o',INK,'名义'),('|',ORANGE,'减步'),('D',GREEN,'加密')]],ncols=3,frameon=False,fontsize=9,loc='upper left',
       bbox_to_anchor=(-.10,-.13),columnspacing=1.2)
    cx=fig.add_axes([.644,.112,.321,.221]);cx.axis('off')
    cx.add_patch(Rectangle((0,0),1,1,fc='#F0F6F5',ec='none'))
    cx.text(.06,.76,'稳定前进仍未达标',color=INK,fontsize=13,weight='bold')
    cx.text(.06,.50,'最高名义步长    1.274 µm/周期  ·  A-K3',fontsize=10.5)
    cx.text(.06,.30,'稳定门槛要求步长超过 50 µm/周期。',fontsize=10.5)
    cx.text(.06,.10,'交替角尚无两档附加摩擦复评。',fontsize=10.5)
    fig.text(.045,.035,'R 与 P 在双芯和三芯均为同一刻度布局。右图横线连接三种数值设置的仿真结果，未估计统计置信区间。',color=MUTED,fontsize=10)
    save(fig,figs/'summary.png')
def training(tab,updates):
    fig=plt.figure(figsize=(13.4,8.0))
    headline(fig,'三条路线各完成 8 轮，方向更新均为一格','上排为每轮两端的 COMSOL 步长。下排为更新后的逐件角度，按最短路径展开，负角与 360° 加该角等价。')
    gr=fig.add_gridspec(2,3,left=.083,right=.976,bottom=.133,top=.752,hspace=.34,wspace=.18)
    for k in (1,2,3):
        rows=[r for r in updates if r['k']==k]
        x=np.arange(8)
        a,b=[fig.add_subplot(gr[h,k-1]) for h in range(2)]
        for ax in (a,b):
            frame(ax)
            ax.set_xticks(x,[r['label'] for r in rows])
            ax.grid(axis='y',color=LIGHT)
            for i in [1,4,7]:ax.axvspan(i-.4,i+.4,color='#F0F5F3',zorder=-2)
            ax.axhline(0,color=MUTED,lw=.65)
        a.set_title(f'{k} 芯    ·    {4+4*k} 维',weight='bold',pad=14,fontsize=13)
        hi=np.array([r['plus'] for r in rows])*1e3
        lo=np.array([r['minus'] for r in rows])*1e3
        a.vlines(x,hi,lo,lw=1.6,color='#AFBFC4')
        a.scatter(x,hi,marker='o',s=41,fc=GREEN,ec='white',lw=.7,label='正端',zorder=4)
        a.scatter(x,lo,marker='D',s=35,fc=ORANGE,ec='white',lw=.7,label='负端',zorder=4)
        a.set(ylim=(-3,3))
        if k==1:
            a.set_ylabel('端点步长 (µm/周期)');b.set_ylabel('中心角度 (°)')
            a.legend(loc='upper right',frameon=False,ncols=2,fontsize=9)
        hist=np.vstack([np.zeros(k),*[r['end_angle'] for r in rows]])
        hist=(hist+180)%360-180
        for j in range(k):
            b.plot(np.arange(-1,8),hist[:,j],lw=2,color=[GREEN,BLUE,ORANGE][j],
                label=f'芯 {j+1}',marker=['o','s','^'][j],mfc='white',ms=5+j,alpha=.95)
        b.set(xticks=np.arange(-1,8),xticklabels=['初']+[r['label'] for r in rows],ylim=(-51,28),yticks=[-45,-30,-15,0,15])
        b.legend(ncols=k,frameon=False,loc='lower left',fontsize=9)
    fig.text(.047,.026,'G 同时扰动几何、位置与分配。浅色列 A 仅改变磁向。端点值用于差分，不能当作中心的独立复评结果。',fontsize=10,color=MUTED)
    save(fig,figs/'training.png')
def numeric(diffs):
    selected=[('O-K2','O-K1'),('O-K3','O-K2'),('O-K3','O-K1'),('P-K1','R-K1'),
              ('O-K2','A-K2'),('O-K3','A-K3'),('R-K3','R-K2'),('P-K3','P-K2')]
    fig=plt.figure(figsize=(12.5,7.3))
    headline(fig,'减步对差值影响很小，空间加密会改变部分差值的判定','各点均来自独立复评。横轴为左项减右项，单位 µm/周期。每组三个点在竖向略微错开。')
    ax=fig.add_axes([.202,.18,.574,.593]);frame(ax)
    ax.axvline(0,lw=1,color=INK);ax.grid(axis='x',color=LIGHT)
    for index,pair in enumerate(selected):
        r=next(a for a in diffs if (a['left'],a['right'])==pair)
        x=[r[col]*1000 for col in ['d0','dt','dh']];y=7-index
        if index%2==0:ax.axhspan(y-.47,y+.47,color='#F4F7F9',zorder=-2)
        for i,(v,m,c) in enumerate(zip(x,['o','|','D'],[INK,ORANGE,GREEN])):
            ax.scatter(v,y+.17-.17*i,s=[48,106,36][i],color=c,marker=m,label=(['名义','0.5 ms','加密'][i] if index==0 else None))
        s=r['status']=='本轮数值复核可分辨'
        ax.text(.225,y,f'{x[0]:+.4f}',va='center',ha='left',color=INK,fontsize=10)
        ax.text(.336,y,'可分辨' if s else '无法区分',va='center',ha='left',fontsize=10,
                color=GREEN if s else ORANGE)
    ax.set(xlim=(-.475,.2),ylim=(-.55,7.55),yticks=np.arange(8)[::-1],yticklabels=[a+' − '+b for a,b in selected])
    ax.text(.225,7.82,'名义差值',color=MUTED,fontsize=10);ax.text(.336,7.82,'判定',color=MUTED,fontsize=10)
    ax.legend(ncols=3,fontsize=10,frameon=False,loc='lower left',bbox_to_anchor=(-.025,-.214))
    fig.text(.044,.025,'判定须三次同号，且名义差值的绝对值大于相对名义的最大偏差。双芯与三芯 P−R 取整后相同，未画入。',fontsize=10,color=MUTED)
    save(fig,figs/'resolution.png')
def contact(tab):
    fig=plt.figure(figsize=(12.5,7.8))
    headline(fig,'末周期的底边接触与支撑转移','每列为一台学习角方案。上排按参考坐标画出接触区，下排为左右半段支撑力。所有时刻使用相同尺度。')
    gr=fig.add_gridspec(2,3,top=.757,bottom=.137,left=.084,right=.971,wspace=.175,hspace=.30)
    for k in (1,2,3):
        r=tab[f'O-K{k}']
        with np.load(OUT/'compressed'/r['trace']) as a:
            t=(a['t'][420:]-.84)/.12*360
            nodes=a['nodes'][:2*r['nx']+1,0]
            x=np.interp(np.arange(4*r['nx']+1)/2,np.arange(len(nodes)),nodes)
            top=fig.add_subplot(gr[0,k-1]);bottom=fig.add_subplot(gr[1,k-1])
            for ax in [top,bottom]:
                frame(ax);ax.set(xlim=(0,360),xticks=[0,90,180,270,360])
            top.pcolormesh(t,x,a['touch'][420:].T,shading='nearest',cmap=ListedColormap(['#E9F0F2',GREEN]),vmin=0,vmax=1)
            top.set(ylim=(0,24),yticks=[0,6,12,18,24])
            top.set_title(f'O-K{k}   /   {k} 芯',weight='bold',fontsize=13,pad=14)
            top.axhline(12,color='white',ls=':',lw=1)
            for j in [0,1]:bottom.plot(t,a['contact'][420:,j]*1000,['-','--'][j],color=[BLUE,ORANGE][j],label=['左段','右段'][j],lw=2)
            bottom.set(ylim=(0,8),yticks=[0,2,4,6,8],xlabel='场相位 (°)')
            bottom.grid(axis='y',color=LIGHT)
            if k==1:
                top.set_ylabel('参考 X (mm)');bottom.set_ylabel('支撑力 (mN)')
                bottom.legend(ncols=2,frameon=False,fontsize=9)
    fig.text(.045,.026,'绿色表示该参考位置的底边位于地面或进入惩罚层，浅色表示脱离。白色虚线对应参考 X = 12 mm。',color=MUTED)
    save(fig,figs/'contact.png')
def tooling():
    fig=plt.figure(figsize=(12.8,7.3))
    headline(fig,'挡块以槽中点为基准，三种芯长共用同一型腔','概念设计   /   mm   /   单侧每格 0.05，左右内端面到中心等距。密封、锁紧和导向部件示意，待工艺验证。')
    ax=fig.add_axes([.055,.44,.89,.347]);frame(ax)
    ax.set(xlim=(-12,12),ylim=(-3.4,4),xticks=np.arange(-10,11,2),yticks=[])
    ax.add_patch(Rectangle((-9.64,-1),19.28,2,color='#DDE7E9'))
    ax.add_patch(Rectangle((-4,-1),8,2,color='#A7D5CE'))
    ax.add_patch(Rectangle((-1,-1),2,2,fill=False,ec=GREEN,ls='--'))
    ax.axvline(0,color=MUTED,ls=':',lw=1)
    ax.text(0,.05,'固定轮廓\n±1',ha='center',va='center',fontsize=9)
    for sign in (-1,1):
        x=sign*4
        ax.add_patch(Rectangle((min(x,x+sign*.8),-1),.8,2,color=INK))
        ax.plot([x,x],[-.98,.98],lw=3,color=ORANGE)
        ax.plot([sign*1.38,sign*8.64],[1.68]*2,color=BLUE,lw=2)
        ax.plot([sign*1.38,sign*8.64],[1.68]*2,ls='',marker='|',color=BLUE,ms=12)
        ax.add_patch(Rectangle((x+sign*.4-.58,1.38),1.16,.6,color=INK))
        ax.plot([x+sign*.4]*2,[.95,1.65],color=INK,lw=4)
        ax.annotate('压紧锁',xy=(x+sign*.4,1.87),xytext=(sign*5.5,3.03),ha='center',arrowprops=dict(arrowstyle='->',color=INK))
        ax.annotate('密封内端面',xy=(x,-.84),xytext=(sign*6,-2.2),ha='center',arrowprops=dict(arrowstyle='->',color=INK))
        ax.text(sign*8.64,2.1,'限位 ±8.64',ha='center',fontsize=9)
        ax.text(sign*1.38,2.1,'±1.38',ha='center',fontsize=9)
    ax.add_patch(FancyArrowPatch((-4,-1.55),(4,-1.55),arrowstyle='<->',mutation_scale=12,color=INK))
    ax.text(0,-2.36,'有效长 8.00  ·  80 格/侧',ha='center',fontsize=11,color=GREEN)
    ax=fig.add_axes([.052,.076,.89,.253]);ax.axis('off')
    for j,(title,items) in enumerate([('01  先定长度',['96 mm³   →   ±8.00   /   160 格','48 mm³   →   ±4.00   /     80 格','24 mm³   →   ±2.00   /     40 格']),
        ('02  沿 Z 取放',['单槽开口 Z=0，槽底 Z=−3','松开压紧锁后沿 +Z 退出挡块','芯沿 +Z 取出，按 +X 基准标箭头']),
        ('03  再装配',['本体下半模预浇至 Z=−1.50','芯和模块中心沿 −Z 放到 Z=0','退出定位头，合模，端部补胶排气'])]):
        x=j/3
        ax.add_patch(Rectangle((x,0),.318,.97,fc='#F0F5F6',ec='none'))
        ax.text(x+.016,.745,title,fontsize=11,weight='bold',color=INK)
        for i,t in enumerate(items):ax.text(x+.016,.528-.193*i,t,fontsize=9.6,color=MUTED)
    save(fig,MFG/'operation.png')
def generate(tab,diffs,updates):
    overview(tab,diffs);training(tab,updates);numeric(diffs);contact(tab);tooling()
