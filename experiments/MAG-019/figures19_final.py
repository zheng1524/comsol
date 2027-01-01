"""Two comparison plates for the completed pilot. Run review19.py first."""
from motion19 import np, OUT, read, rows, trajectory
from evidence19 import plate,label,foot,export,Line2D,BLUE,RED,GRID,NOTE,INK,decorate,TEAL



HI=['H0','HA','HB']
COLOR=[NOTE,BLUE,RED]
r=read(OUT/'review.json')
d={(row['name'],row['window']):row for row in rows(OUT/'motion.csv')}
def legend(f,x,y,c,text):
    f.add_artist(Line2D([x,x+.024],[y,y],color=c,transform=f.transFigure,lw=3))
    label(f,x+.034,y,text,10.8,c,1)
def history():
    f=plate('A 几乎未增加总推进，B 在中段向右偏移','B03 同一初形、同一充磁方向。球心 (50, 0, −68) mm，周期 150 ms。世界坐标 X 向前、Y 向左、Z 向上，起转时质心归零。',7,'MAG-019  /  COMSOL')
    for j,(n,kind) in enumerate(zip(HI,['初形','A 候选 · TS','B 候选 · G1p'])):
        row=d[n,'full'];x=.05+j*.311
        legend(f,x,.788,COLOR[j],f"{n}   {kind}")
        label(f,x,.734,f"前进 {float(row['X']):.2f} mm    {'左移' if float(row['Y'])>0 else '右移'} {abs(float(row['Y'])):.2f} mm",11,INK,1)
    label(f,.05,.643,'世界坐标中的质心轨迹',12.5,INK,1)
    label(f,.607,.643,'每圈前进量   /   世界 X，mm',11.4,INK,1)
    label(f,.607,.36,'每圈机体横移   /   左正、右负，mm',11.4,INK,1)
    left=f.add_axes([.09,.195,.46,.41])
    h=f.add_axes([.645,.433,.30,.164]);v=f.add_axes([.645,.143,.30,.168])
    for ax in [left,h,v]:decorate(ax)
    left.set_aspect('equal',adjustable='box')
    left.set(xlim=(-2,47),ylim=(-18,7),xticks=np.arange(0,46,10),yticks=[-15,-10,-5,0,5],xlabel='前进 X   /   mm',ylabel='左移 Y   /   mm')
    left.grid(axis='x',color=GRID,lw=.7)
    jx=np.arange(1,7)
    for ax in [h,v]:
        ax.set_xticks(jx);ax.set_xlim(.5,6.5);ax.axhline(0,color=NOTE,lw=.65)
    h.set(ylim=(-.5,18),yticks=[0,5,10,15])
    v.set(ylim=(-11.5,4.4),yticks=[-10,-5,0,4])
    v.axvspan(2.5,4.5,color='#FFF1E9',zorder=-2)
    for k,n in enumerate(HI):
        t,T,_=trajectory(n);c=COLOR[k]
        x=t['X']-t['X'][0];y=t['Z'][0]-t['Z']
        left.plot(x,y,color=c,lw=1.65,alpha=.92)
        left.scatter(x[T::T],y[T::T],facecolors=c,edgecolors='white',linewidths=.6,s=28,zorder=6)
        left.scatter(x[-1],y[-1],s=69,marker='D',color=c,edgecolors='white',linewidths=.7,zorder=8)
        a=r['high'][n]
        h.plot(jx,a['world_x_per_cycle'],color=c,marker='o',lw=1.55,ms=4)
        v.bar(jx+(k-1)*.235,a['body_left_per_cycle'],width=.222,color=c)
        if n=='HB':
            for j,off in [(1,(-6,-16)),(2,(6,10)),(3,(-15,-14)),(4,(-11,-15)),(5,(0,-17)),(6,(8,-8))]:
                left.annotate(str(j),(x[j*T],y[j*T]),xytext=off,textcoords='offset points',color=c,fontsize=10,weight='bold')
    left.text(2.3,-8.6,'第 3、4 圈合计',color=NOTE,fontsize=10)
    by=r['high']['HB']['body_left_per_cycle']
    left.text(2.3,-11.55,f'机体向右 {abs(sum(by[2:4])):.2f} mm',color=RED,fontsize=12,weight='bold')
    left.text(2.3,-14.5,f'后两圈向左 {sum(by[4:]):.2f} mm',color=INK,fontsize=10)
    label(f,.052,.119,'圆点标出每圈结束位置，菱形为终点。橙色数字标注 B 的周期序号。',9.9,NOTE)
    foot(f,'每条轨迹均含 6 个驱动周期。原网格验证使用两件替补设计，三件均有冲击和近零支撑告警。','32 × 6 × 8  /  1 ms')
    export(f,'07_validation')
def steps():
    f=plate('四个提案的目标增量都与预测反号','同一 B03 初形、相同驱动、粗网格四周期。左图用第 3–4 圈的机体增量检验预测，右图对比全程世界位移。',8,'MAG-019  /  COMSOL')
    label(f,.055,.788,'相对初形的目标增量   /   mm/周期',12.1,INK,1)
    label(f,.554,.788,'同工况下的净位移   /   mm',12.1,INK,1)
    legend(f,.058,.722,BLUE,'线性预测');legend(f,.221,.722,RED,'COMSOL 正向复算')
    ax=f.add_axes([.094,.266,.379,.398]);decorate(ax)
    ax.axhline(0,color=INK,lw=.9);ax.set_ylim(-5,10)
    ax.set_xticks(range(4),['TF','TA','TB','TS'])
    for j,z in enumerate(r['linear_fit']['steps']):
        assert z['name']==['TF','TA','TB','TS'][j]
        for off,kind,col in [(-.17,'predicted',BLUE),(.17,'observed',RED)]:
            y=z[kind]
            ax.bar(j+off,y,width=.32,color=col)
            ax.text(j+off,y+(.42 if y>0 else -.42),f'{y:+.2f}',color=col,fontsize=10,va='bottom' if y>0 else 'top',ha='center',weight='bold')
    for x,name in [(.56,'四周期'),(.706,'前进 X'),(.873,'左移 Y')]:
        label(f,x,.721,name,10.5,NOTE,1)
    cases=['W1','TA','TB','TS','G1p','Mdiff','Mpair']
    for k,n in enumerate(cases):
        g=d[n,'full'];x=float(g['X']);y=float(g['Y'])
        h=.651-k*.067
        c=NOTE if k==0 else BLUE if k<5 else TEAL
        lab=['初形 W1','纵向 TA','左移 TB','巡检 TS','探针 G1p','调角 Mdiff','调角 Mpair'][k]
        label(f,.56,h,lab,10.25,c,1)
        for v,base,scale,b in [(x,.705,.00235,.844),(y,.891,.00265,.961)]:
            f.add_artist(Line2D([base,base],[h-.02,h+.02],color=GRID,transform=f.transFigure,lw=1))
            f.add_artist(Line2D([base,base+v*scale],[h,h],color=c,transform=f.transFigure,lw=8,solid_capstyle='butt'))
            label(f,b,h,f'{v:+.2f}',10,INK,0,'right')
    label(f,.055,.174,'TF、TA、TS 检查机体前进，TB 检查向左移动。',10.5,NOTE)
    label(f,.055,.126,'三表面合成 RMS 为 66.8–68.0 μm。',10.5,NOTE)
    label(f,.558,.174,'仅调充磁角也能大幅改变推进。',10.8,TEAL,1)
    label(f,.558,.126,'两个调角对照的横移均未超过 0.13 mm。',10,NOTE)
    foot(f,'调角组保持原始形态。这里只比较两个充磁设置，未做等预算的充磁方向优化。','16 × 6 × 5  /  1 ms')
    export(f,'08_predictions')
if __name__=='__main__':history();steps()
