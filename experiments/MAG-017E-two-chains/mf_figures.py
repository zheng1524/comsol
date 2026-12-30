"""Communicate mesh error separately from measured physical design changes."""
from mf_gate import *
from mf_mesh import coarse,m
from shape_e import style,plt,INK,RED,GREEN,GOLD,GREY,BLUE,design_page
from kinematics_e import trace,decorate,draw,bounds,track
OUT=F/'figures'
def frame(title,sub,shape=(12.6,7.8)):
    OUT.mkdir(parents=True,exist_ok=True);style()
    fig=plt.figure(figsize=shape)
    fig.text(.044,.929,title,weight='bold',fontsize=17)
    fig.text(.045,.879,sub,color=GREY,size=10)
    return fig
def save(fig,name):
    fig.savefig(OUT/(name+'.png'),dpi=140);plt.close(fig)
def lineplot(ax,x,y,label,clr,dash=False):
    ax.plot(x,y,lw=1.4,ls='--' if dash else '-',color=clr,label=label)
def paired_high():
    assert (F/'A.json').exists()
    n=['G0']+HOLD;t=[trace(h) for h in n];v=[metrics(h) for h in n]
    z=[load_json(S/'plans'/(h+'.json')) for h in HOLD]
    fig=frame('同一方向走半步与整步，六圈改善了多少','G0 谱系   ·   原网格 COMSOL 实测   ·   两次均从同一亲本静止起算   ·   正的变化量表示比原来多向 +X 移动')
    g=fig.add_gridspec(2,2,left=.076,right=.965,bottom=.14,top=.787,hspace=.58,wspace=.19)
    a,b,c,d=[fig.add_subplot(i) for i in g]
    colors=[INK,GOLD,GREEN];labels=['初形','半步','整步']
    x=np.arange(300,1201);idx=np.arange(300,1201,150)
    for k,q in enumerate(t):
        lineplot(a,x,q['dx_since_300_mm'][300:],labels[k]+f"   {v[k]['S6_mm']:+.6f} mm",colors[k],k!=2)
        if k:
            vals=(q['dx_since_300_mm']-t[0]['dx_since_300_mm'])*1000
            lineplot(b,x,vals[300:],labels[k]+f'   {vals[-1]:+.3f} μm',colors[k])
            b.scatter(idx,vals[idx],color=colors[k],s=13,zorder=4)
    for ax,lab in [(a,'质心累计位移  /  mm'),(b,'相对初形的位移变化  /  μm')]:
        ax.set_title(lab,loc='left',size=11);decorate(ax,(300,1200))
        ax.legend(fontsize=8,framealpha=.86,loc='lower left');ax.set_xlabel('绝对时间 / ms',fontsize=9)
    y=np.arange(3)
    for k,r in enumerate(z,1):
        h=[q['rms']*1000 for q in r['changes']];s=y+(k-1.5)*.35
        c.barh(s,h,height=.315,color=colors[k])
        for x0,yy in zip(h,s):c.text(x0+.025,yy,f'{x0:.3f}',va='center',size=8)
        deg=r['angle_change_deg']
        d.barh(s[:2],deg,height=.315,color=colors[k])
        for x0,yy in zip(deg,s):d.text(x0+np.sign(x0)*.005,yy,f'{x0:+.4f}°',va='center',ha='left' if x0>0 else 'right',size=8)
    for ax,labels0,lab in [(c,['外壳','芯 1','芯 2'],'制造修复后的表面法向位移 RMS  /  μm'),
                           (d,['芯 1','芯 2'],'两芯均匀充磁角变化  /  °')]:
        ax.set_yticks(np.arange(len(labels0)),labels0);ax.invert_yaxis();ax.tick_params(length=0,labelsize=9)
        ax.set_title(lab,size=11,loc='left');ax.margins(x=.25);ax.axvline(0,color=GREY,lw=.7)
    fig.text(.045,.049,'金色为半步，绿色为整步。左上曲线接近重合，右上以微米显示差值。原有净位移为负，六圈差值需结合终点符号和资格阅读。',color=GREY,size=9)
    save(fig,'joint')
    for h in HOLD:design_page('G0',h,OUT)
def low(name):
    return np.genfromtxt(F/'low'/name/'trace.csv',delimiter=',',names=True)
def trajectory(name='G0'):
    h=trace(name);l=low(name);z=load_json(F/'low'/name/'audit.json')
    start=300;end=600
    fig=frame(f'{name}    /    同一构型的粗、细网格对照',
       '只比较双方共有的前两圈。横轴为绝对时间，驱动从 300 ms 开始。红线为粗网格两圈实测，深蓝线为原网格六圈计算的同期截面。',(12.6,8.3))
    x=np.arange(601)
    yr=[q['X_mm'][600]-q['X_mm'][300] for q in (h,l)]
    fig.text(.05,.809,f'原网格    {yr[0]:+.5f} mm',size=13,weight='bold')
    fig.text(.344,.809,f'粗网格    {yr[1]:+.5f} mm',size=13,weight='bold',color=RED)
    fig.text(.64,.809,f'网格差值    {yr[1]-yr[0]:+.5f} mm',size=13,weight='bold',color=GREY)
    g=fig.add_gridspec(3,2,left=.075,right=.965,top=.723,bottom=.099,hspace=.63,wspace=.2)
    for k,(i,field,title,unit) in enumerate(zip(g,['dx_since_300_mm','roll_deg','N_over_W','cop_ref_mm','low_share','Z_mm'],
       ['质心位移','有符号侧倾，含预载','驱动段承载','承重中心参考坐标','低 X 半区承重占比','相对开转时的横移'],
       ['mm','°','倍自重','mm','%','mm'])):
        ax=fig.add_subplot(i);a=0 if k==1 else 300
        for j,q in enumerate([h,l]):
            v=q[field][:601].copy()
            if k==4:v*=100
            if k==5:v-=v[300]
            lineplot(ax,x[a:],v[a:],['原网格','粗网格'][j],[INK,RED][j],j==0)
        if a==0:ax.axvspan(0,300,color='#ece9da',alpha=.65,zorder=-2)
        ax.axvspan(450,600,color='#edf3f5',zorder=-2);decorate(ax,(a,600))
        ax.set_xticks(np.arange(a,601,100 if a==0 else 50));ax.set_title(title+'  /  '+unit,loc='left',size=10)
    fig.text(.045,.03,f"原设计的外壳、两芯和充磁角未改动。红蓝差异为离散误差。粗网格用时 {z['duration_s']/60:.2f} 分钟，末四圈未在粗网格上求解。",color=GREY,size=9)
    save(fig,name+'_mesh')
def sketch(name='G0'):
    from mf_low import nodes
    from metrics_e import unpack,_markers
    w=MF/'low'/name
    with np.load(w/'mesh.npz') as z:g=dict(z)
    lines=[np.fromstring(b[9:],sep=' ')[1:] for b in (w/'batch.log').read_bytes().splitlines() if b.startswith(b'M17 NODE ')]
    u=np.array(lines).reshape(601,3,-1).transpose(0,2,1)*1e-6
    high=trace(name);lo=low(name)
    _,a,_=m.restore(name);ps=[m.edge(a[0]),m.edge(a[1]),m.edge(a[2]),g['pcb_markers_mm'],g['battery_markers_mm']]
    gh,_,_,uh=unpack(name,True)
    times=[300,337,375,412,450,487,525,562,600]
    fine={t:[_markers(gh,q,uh)(t,t+1)[0] for q in ps] for t in times}
    lut=[coarse().transfer(g,q) for q in ps]
    rough={t:[f@(g['x']+u[t]) for f in lut] for t in times}
    ext=bounds([fine,rough])
    fig=frame('同磁极相位的实际变形与承重','G0   ·   原设计保持不变   ·   侧视，节点位移原值   ·   绿、黄为两芯，蓝为 PCB，灰为电池   ·   下方数值为低 X 半区的承重百分比')
    for i in range(4):
        ds=[fine,rough][i%2];q=[high,lo][i%2];y=.687-i*.18
        fig.text(.04,y+.040,['原网格','粗网格'][i%2],color=[INK,RED][i%2],weight='bold',size=11)
        fig.text(.04,y+.005,'第 %d 圈'%(1+i//2),color=GREY,size=9)
        for j in range(5):
            t=times[4*(i//2)+j];x=.202+.174*j
            if i==0:fig.text(x,.80,f'顺时针  {2.4*(t-300):.1f}°',ha='center',size=9)
            ax=fig.add_axes([x-.081,y-.009,.165,.12])
            draw(ax,ds[t],False,ext)
            fig.text(x,y-.03,f"{t} ms  |  {q['low_share'][t]*100:.1f} %",ha='center',size=9,color=[INK,RED][i%2])
    fig.text(.04,.038,'两行的轮廓来自同一组材料标记在不同网格中的插值。两种模型使用完全相同的空间尺度、时间采样、地面与外场。',size=9,color=GREY)
    save(fig,name+'_phases')
def paired_low():
    b=load_json(F/'B.json')
    valid=b['samples']
    if len(valid)<2:return
    a=load_json(F/'low/G0/audit.json')
    rows=[]
    for name in valid[1:]:
        v=load_json(F/'low'/name/'audit.json');p=load_json(S/'plans'/(name+'.json'))
        dl=v['S2_mm']-a['S2_mm'];_,dh2,dh6=score(name)-score('G0')
        rows.append(dict(name=name,shape_rms_um=[r['rms']*1000 for r in p['changes']],angles_deg=p['angle_change_deg'],
              change_S2_low=dl,change_S2_high=dh2,change_S6_high=dh6,estimate_S6=b['k']*dl if 'k' in b else None))
    csv_file(F/'pair_deltas.csv',rows)
    fig=frame('改动相同，两个网格是否判断出相同的方向','下图以各模型自身的 G0 为参照。前两圈比较使用实测值，六圈估计只在校准成功后显示。正值代表向 +X 改善。',(11.9,5.7))
    y=np.arange(len(rows))
    for k,(key,key2,title) in enumerate([('change_S2_high','change_S2_low','前两圈净位移变化 / μm'),
            ('change_S6_high','estimate_S6','六圈净位移变化 / μm')]):
        ax=fig.add_axes([.102+.461*k,.205,.38,.527])
        for i,q in enumerate([key,key2]):
            if rows[0][q] is None:continue
            vals=np.array([v[q] for v in rows])*1e3
            lab='原网格实测' if not i else ('粗网格实测' if k==0 else '由粗网格估计')
            ax.barh(y+(i-.5)*.32,vals,.29,color=[INK,RED][i],label=lab)
            for vx,vy in zip(vals,y+(i-.5)*.32):
                ax.annotate(f'{vx:+.2f}',(vx,vy),xytext=(3 if vx>=0 else -3,0),textcoords='offset points',ha='left' if vx>=0 else 'right',va='center',size=8)
        ax.set_yticks(y,[v['name'] for v in rows],size=8)
        ax.invert_yaxis();ax.margins(x=.30);ax.axvline(0,color=GREY,lw=.7)
        ax.set_title(title,loc='left',size=11);ax.legend(fontsize=8,loc='upper center',ncol=2,bbox_to_anchor=(.5,-.10),frameon=False)
    fig.text(.045,.045,'004、005 为校准方向。007、008 为独立的联合半步与整步。未完成的配对留空。',size=9,color=GREY)
    save(fig,'pairs')
if __name__=='__main__':
    if sys.argv[1]=='joint':paired_high()
    if sys.argv[1]=='mesh':trajectory();sketch()
    if sys.argv[1]=='compare':paired_low()
