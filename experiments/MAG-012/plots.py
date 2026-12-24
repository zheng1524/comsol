"""Summaries drawn from scored trajectories after all proposals are frozen."""
from analyze import *
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.font_manager as fm
from matplotlib.colors import LinearSegmentedColormap
font=fm.FontProperties(fname=os.environ.get('MAG_FONT','C:/Windows/Fonts/msyh.ttc'))
fm.fontManager.addfont(font.get_file())
ink='#13354a'; teal='#087e77';rust='#cc482f';muted='#526b7b'
mpl.rcParams.update({'font.family':font.get_name(),'axes.unicode_minus':False,'axes.spines.top':False,
    'axes.spines.right':False,'axes.edgecolor':'#b3c6cc','axes.labelcolor':ink,
    'text.color':ink,'xtick.color':muted,'ytick.color':muted,'font.size':11,'figure.facecolor':'white'})
FIG=ROOT/'figures'
def finish(fig,name,title,note):
    fig.suptitle(title,x=.055,y=.975,ha='left',fontsize=17,fontweight='bold')
    fig.text(.055,.027,note,ha='left',fontsize=10,color=muted)
    fig.savefig(FIG/(name+'.png'),dpi=140);plt.close(fig)
def plots(full=False):
    parent,fail=read(OUT/'selection.json')['chosen']
    trials=[parent,parent+'_gradient',parent+'_joint']
    cn=['双芯亲代','投影梯度','联合扰动'];colors=[ink,teal,rust]
    scored=read_table('quarters')
    fig,axs=plt.subplots(2,3,figsize=(14,7.8))
    fig.subplots_adjust(top=.84,left=.07,right=.98,bottom=.13,hspace=.52,wspace=.25)
    for j,g in enumerate('HL'):
        for i,t in enumerate(trials):
            name=label(t,g)
            rows=[u for u in scored if u['tag']==name]
            if len(rows)!=4:continue
            net=np.array([float(row['J_mm']) for row in rows])
            qs=np.array([[float(row[f'q{k}_mm']) for k in range(1,5)] for row in rows])
            rr=np.array([[float(row[k+'_mm']) for k in ('forward','retreat')] for row in rows])
            x=np.arange(1,5)
            axs[j,0].plot(x,net,marker='o',lw=2,color=colors[i],label=cn[i])
            axs[j,1].bar(x+(i-1)*.23,qs.mean(0),.215,color=colors[i])
            axs[j,2].bar(i,rr[:,0].mean(),.58,color=colors[i])
            axs[j,2].bar(i,-rr[:,1].mean(),.58,color=colors[i],alpha=.5)
            axs[j,2].plot(i,net.mean(),'o',markeredgecolor=ink,color='white')
        for k,title in enumerate(['逐周期净步长','四段有符号位移均值','前进、回退与净值']):
            ax=axs[j,k];ax.axhline(0,color='#a7b9bc',lw=.7);ax.set_axisbelow(True)
            ax.grid(axis='y',alpha=.22)
            ax.set_title(('高摩擦' if not j else '低摩擦')+'  /  '+title,fontsize=12,loc='left')
            if k==0:ax.set_xticks(np.arange(1,5),['4–5T','5–6T','6–7T','7–8T']);ax.set_ylabel('毫米')
            if k==1:ax.set_xticks(np.arange(1,5),['0–90°','90–180°','180–270°','270–360°'])
            if k==2:ax.set_xticks(range(3),cn)
    axs[0,0].legend(loc='upper left',frameon=False,bbox_to_anchor=(1.25,1.44),ncol=3)
    finish(fig,'cycles','相同三维起点的两种试更','相位零为满幅磁场指向 +X。右图负柱为回退，白点为净值。包括被拒绝的完整轨迹，不能据此单独判定改善。')
    fig,axs=plt.subplots(2,3,figsize=(14,8))
    fig.subplots_adjust(top=.86,bottom=.13,left=.075,right=.93,hspace=.4,wspace=.27)
    palette=LinearSegmentedColormap.from_list('pressure',['#eff7f5','#55aea2','#164367'])
    for j,(feature,cmap,lim) in enumerate([('kappa','RdBu_r',(-.04,.04)),('share',palette,(0,.5))]):
        for k,(name,caption) in enumerate([(label(parent,'H'),'双芯亲代 · 高摩擦'),(label(parent,'L'),'双芯亲代 · 低摩擦'),
                                             (label(parent+'_gradient','L'),'梯度试更 · 低摩擦')]):
            q=load(OUT/'sections'/(name+'.npz'))
            ax=axs[j,k]
            a=ax.imshow(q[feature][160:].T,aspect='auto',origin='lower',extent=(4,8,.5,16.5),interpolation='nearest',cmap=cmap,vmin=lim[0],vmax=lim[1])
            for t in [5,6,7]:ax.axvline(t,lw=.7,color=ink,alpha=.4)
            ax.set_xticks(range(4,9));ax.set_yticks([1,4,8,12,16])
            if k==0:ax.set_ylabel('参考 X 段号')
            ax.set_title(caption,fontsize=12,loc='left')
            if j:ax.set_xlabel('时间 / T')
        cb=fig.colorbar(a,ax=axs[j,:],fraction=.03,pad=.015)
        cb.set_label('曲率变化 / (1/mm)' if not j else '承载份额')
    finish(fig,'support','固定材料段的形变和支撑转移','上排为侧剖中心线相对初态的曲率。下排白色为承载低于体重 1% 的帧。分段沿 X 增大，超过色阶的值按端色显示。')
    if full:
        fig,axs=plt.subplots(2,2,figsize=(12,7.8))
        fig.subplots_adjust(top=.85,left=.09,right=.98,bottom=.13,hspace=.42,wspace=.23)
        tilt_table=[]
        for j,g in enumerate('HL'):
            for angle,color in zip([-2,0,2],[rust,ink,teal]):
                a=result3(parent,g,angle)
                t=trajectory(a['name']);k=np.arange(len(t['cm']))/40
                axs[j,0].plot(k[::40],t['roll'][::40,1],marker='o',color=color,label=f'{angle:+}°')
                axs[j,1].plot(k,t['cm'][:,2]-t['cm'][0,2],lw=1.6,color=color)
                tilt_table.append(dict(tag=a['name'],degrees=angle,ground=g,phase_zero_pcb=t['roll'][::40,1],
                    z_by_T=t['cm'][::40,2]-t['cm'][0,2],D=a['D'],numeric=a['numeric'],usable=a['usable'],
                    initial_gap=a['initial_clearance'],peak_deg=a['roll_peak'],issues=a['issues']))
            for h,title in enumerate(['同相位 PCB 侧倾 / °','质心横漂 / mm']):
                ax=axs[j,h];ax.grid(alpha=.2);ax.set_xlabel('时间 / T')
                ax.set_title(('高摩擦' if not j else '低摩擦')+'  /  '+title,loc='left')
        axs[0,0].legend(ncol=3,frameon=False,bbox_to_anchor=(1.75,1.47))
        finish(fig,'tilt','双芯亲代的初始微倾复核','绕 X 轴分别施加 ±2°。左图只取场指向 +X 的整周期时刻，右图保留每周期 40 个间隔。')
        table('tilt',tilt_table)
if __name__=='__main__':plots('full' in sys.argv)

