"""First two centerline depths. Identical axes across layouts and conditions."""
from evidence19 import np,plate,label,foot,export,Line2D,BLUE,RED,GRID,NOTE,INK,decorate
from motion19 import trajectory,motion
def draw():
    f=plate('把磁源移远 8 mm，B03 仍能连续迈出两步',
            'COMSOL 粗网格。两种初形使用相同充磁方向，球心 X = 50 mm、Y = 0，每 120 ms 转一圈。所有曲线从起转时刻开始。',6,'MAG-019  /  初筛')
    for j,c in enumerate((BLUE,RED)):
        x=.059+.14*j
        f.add_artist(Line2D([x,x+.025],[.794,.794],color=c,lw=2.4,transform=f.transFigure))
        label(f,x+.036,.793,['B05','B03'][j],11.3,c,1)
    label(f,.536,.794,'下排虚线为 9 倍自重参考线。灰色竖线为周期分界。',10.5,NOTE)
    for i,h in enumerate([68,76]):
        x=.095+.469*i
        label(f,x,.722,f'球心在地面下 {h} mm',12.4,INK,1)
        ax=f.add_axes([x,.438,.367,.228])
        force=f.add_axes([x,.172,.367,.162])
        for a in (ax,force):
            decorate(a);a.axvline(120,c=NOTE,lw=.8,alpha=.62)
            a.set_xlim(0,240);a.set_xticks([0,60,120,180,240])
        ax.set(ylim=(-1,16.5),yticks=[0,5,10,15])
        ax.tick_params(labelbottom=False)
        force.set(ylim=(-.5,16),yticks=[0,5,9,15],xlabel='起转时间   /   ms')
        force.axhline(9,c=NOTE,lw=.85,ls='--')
        if not i:ax.set_ylabel('前进 ΔX   /   mm');force.set_ylabel('法向力 / 自重')
        for j,c in enumerate((BLUE,RED)):
            n='P0'+str(i*2+j+1)
            t,T,meta=trajectory(n)
            assert T==120 and meta['rig']['h']==h and meta['root']==('B05','B03')[j]
            dx=t['X']-t['X'][0];dt=t['ms']-t['ms'][0];v=motion(t,T)
            ax.plot(dt,dx,c=c,lw=2.0)
            ax.scatter([120,240],dx[::120][1:],color=c,s=26,edgecolors='white',linewidths=.7,clip_on=False,zorder=4)
            force.plot(dt,t['N_by_W'],c=c,lw=1.33)
            label(f,x+.221*j,.686,f'{meta["root"]}  {dx[-1]:+.2f} mm',11,c,1)
            label(f,x+.221*j,.378,f'峰值  {v["peak"]:.2f} 倍',10.3,c,1)
    foot(f,'B03 在 68 mm 时最长连续近零支撑为 16 ms，76 mm 时为 0 ms。两个距离的接触峰值都超限，仍需长程复核。','COMSOL  /  1 ms 取样')
    export(f,'06_compare')
if __name__=='__main__':draw()
