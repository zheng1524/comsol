"""Use exported nodal positions and the reconstructed local contact signals."""
from compare_drive import *
from kinematics_e import track,draw,bounds
def figure(name):
    theme()
    t=read(S/'contact'/(name+'_frames.csv'))
    x=read(S/'traces'/(name+'.csv'))
    k=t['ms']>=1050
    tau=t['ms'][k]-1050
    def speed(side):
        y=t[side+'_N'][k]
        return np.divide(t[side+'_pos'][k]-t[side+'_neg'][k],y,out=np.full(len(y),np.nan),where=y>1.e-6)
    a,b=speed('lo'),speed('hi')
    s=t['lo_N'][k]/t['normal_N'][k]*100
    if name=='H0':
        choices=[1110,1130,1150]
        assert a[79]>0>=a[80]
    else:choices=[1110,1130,1150]
    positions=track(name,choices)
    lim=bounds([positions])
    fig=plt.figure(figsize=(12.1,8.0))
    fig.text(.044,.944,f'{name}    |    哪一端在承重，哪一端在后滑？',weight='bold',fontsize=17)
    fig.text(.044,.903,'第六圈  /  同尺度侧视投影，低 X 在左，目标方向向右。速度取接触积分点相对地面的有符号速度，按法向载荷加权。',size=10,color=MUTED)
    for i,q in enumerate(choices):
        left=.042+i*.319
        ax=fig.add_axes([left,.684,.293,.152])
        draw(ax,positions[q],False,lim)
        ax.set_aspect('equal')
        fig.text(left,.845,str(q)+' ms    /    '+str(round((q-1050)*2.4))+'°',weight='bold',size=11)
        fig.text(left,.657,f"低 X 承重 {s[q-1050]:.1f}%    速度 {a[q-1050]:+.2f} mm/s",color=BLUE,size=10)
    fig.text(.043,.592,'低 X 端在前摆结束时几乎卸载' if name=='H0' else '接触与质心运动',weight='bold',fontsize=12)
    fig.text(.595,.592,'第三段   1125–1162 ms',color=RED,weight='bold',fontsize=10)
    for i in range(3):
        ax=fig.add_axes([.12,.416-.157*i,.80,.126])
        ax.axvspan(1125,1162,color='#fff0e5',zorder=-2)
        for q in choices:ax.axvline(q,c=MUTED,ls=':',lw=.7)
        if i==0:
            ax.fill_between(tau+1050,0,s,color=BLUE,alpha=.16)
            ax.plot(tau+1050,s,c=BLUE,lw=1.9)
            ax.plot(tau+1050,100-s,c=GREEN,lw=1.9)
            ax.set_ylim(0,100);ax.set_yticks([0,50,100]);ax.set_ylabel('承重占比  /  %')
        elif i==1:
            ax.axhline(0,c='#94a5ac',lw=.65)
            ax.plot(tau+1050,a,c=BLUE,lw=1.9)
            ax.plot(tau+1050,b,c=GREEN,lw=1.9);ax.set_ylabel('接触速度\nmm/s',rotation=0,ha='right',va='center')
        else:
            dx=x['X_mm'][1050:]-x['X_mm'][1050]
            ax.axhline(0,c='#94a5ac',lw=.65)
            ax.plot(tau+1050,dx,c=INK,lw=2.2)
            ax.set_ylabel('质心相对圈首\nmm',rotation=0,ha='right',va='center')
            ax.set_xlabel('时间  /  ms')
        ax.set_xlim(1050,1200);ax.set_xticks([1050,1087,1110,1130,1150,1162,1200])
        if i<2:ax.set_xticklabels([])
        ax.tick_params(labelsize=9,length=2)
    fig.text(.79,.592,'● 低 X',color=BLUE,weight='bold');fig.text(.875,.592,'● 高 X',color=GREEN,weight='bold')
    fig.text(.044,.019,'分区随材料固定，以模具参考 X = 50 mm 为界。投影内色块为芯和刚件的凸包。上图速度为瞬时区域平均值，接触者会随变形改变。',size=9,color=MUTED)
    fig.savefig(S/'contact'/(name+'.png'),dpi=165);plt.close(fig)
if __name__=='__main__':
    for n in sys.argv[1:]:figure(n)
