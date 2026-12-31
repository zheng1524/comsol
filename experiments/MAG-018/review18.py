"""Reproducible checkpoint analysis of 18 L trials and paired H references."""
from evidence18 import *
M=OUT/'metrics'
def m(name):return read(M/(name+'.json'))
def gap(x,y):return abs((x-y+180)%360-180)
def screen_review():
    cases=['L%02d'%i for i in range(18)]+['H14','H11']
    data={n:m(n) for n in cases}
    usable=[n for n in cases[:18] if data[n]['solved'] and not data[n]['fail']]
    positive=[n for n in cases[:18] if data[n]['score']['bx']>0]
    assert len(usable)==11 and len(positive)==6 and all('impact' in data[n]['fail'] for n in positive)
    assert all(data[n]['score']['bx']<0 for n in usable)
    for a,b,key in [('L08','L09','z'),('L11','H11',None),('L14','H14',None)]:
        qa,qb=[read(OUT/'native'/(n+'.json'))['spec'] for n in (a,b)]
        assert qa['hashes']==qb['hashes'] and qa['pose']==qb['pose']
        assert {k:v for k,v in qa['rig'].items() if k!=key}=={k:v for k,v in qb['rig'].items() if k!=key}
    d1,d2=[data[n]['score'] for n in ('L08','L09')]
    allv=[]
    for n in cases:
        r=data[n];v=paths(n);T=r['rig']['T']
        for j in range(r['full']['periods']):
            a=(2+j)*T;b=a+T
            # Split the driven load samples into disjoint (a,b] intervals.
            t=v[a+1:b+1];R=t['N_by_W']
            dx,dz,x,z=[v[k][b]-v[k][a] for k in ('X','Z','bx','bz')]
            np.testing.assert_allclose([dx,dz,x,z],r['full']['cycles'][j],atol=1.e-8,rtol=0)
            allv.append(dict(name=n,cycle=j+1,X=dx,Z=dz,bx=x,bz=z,body_angle=np.degrees(np.arctan2(z,x)),
                yaw_delta=v['yaw'][b]-v['yaw'][a],max_yaw=abs(t['yaw']).max(),Z_eff=abs(z)/(v['absZ'][b]-v['absZ'][a]),
                peak_w=R.max(),samples_gt9=int((R>9).sum()),time_peak_ms=int(t['ms'][R.argmax()])))
    savecsv(OUT/'checkpoint_cycles.csv',allv)
    put(OUT/'checkpoint.json',dict(physical_only=usable,forward_mean=positive,
        positive_and_pass=sorted(set(usable)&set(positive)),off_axis_body_deg=gap(d1['body_angle'],d2['body_angle']),
        off_axis_world_deg=gap(d1['world_angle'],d2['world_angle']),
        description='L08 and L09 have different drives, identical design. No morphology inference.',
        grade='First 18 L and 2 H only. See scores.csv for later trials.'))
    return data
def motion(data):
    name='10_screen'
    saved=cached(name,[sha(Path(__file__)),sha(OUT/'checkpoint_cycles.csv')])
    if not saved:return
    f=plate('磁铁侧移改变了运动方向，两组仍有后退','左图仅改变球心 Z 偏置。右图是两组独立工况的网格对照，展示同一初形的逐周期净位移。',10,'MAG-018   /   COMSOL')
    label(f,.060,.797,'同一初形，球心 Z 偏置相反',13.5,INK,1)
    label(f,.512,.797,'粗网格前两周期与原网格六周期',13.5,INK,1)
    for x,c,t in [(.513,BLUE,'78 mm · 120 ms'),(.742,TEAL,'75 mm · 180 ms')]:
        label(f,x,.747,t,10.5,c,1)
    ax=f.add_axes([.078,.209,.363,.504])
    ax.set_aspect('equal',adjustable='box')
    ax.axvline(0,lw=.8,c=NOTE);ax.axhline(0,lw=.8,c=NOTE)
    ax.grid(c=GRID,lw=.7,alpha=.68)
    ax.set_xlim(-1.25,1.92);ax.set_ylim(-2.46,2.46)
    ax.set_xlabel('机体累计 X  /  mm');ax.set_ylabel('机体累计 Z  /  mm')
    for n,c in zip(['L08','L09'],[BLUE,RED]):
        t=paths(n)[300:]
        x=t['bx']-t['bx'][0];z=t['bz']-t['bz'][0]
        ax.plot(x,z,c=c,lw=1.15,alpha=.66)
        ax.plot(x[::150],z[::150],color=c,ls=(0,(3,3)),lw=1.4)
        ax.scatter(x[::150],z[::150],s=[15,40,70],c=c,ec='white',lw=.7,zorder=5)
        y=-1 if n=='L08' else 1
        ax.text(.33,1.60*y,n+'    Z '+('＋14' if n=='L08' else '−14')+' mm',fontsize=10.1,weight='bold',color=c)
        ax.text(.33,1.60*y-.25,'偏航峰值 %.2f°'%data[n]['score']['heading_max'],fontsize=9.1,color=NOTE)
    ax.text(.34,.08,'起点',fontsize=9,color=NOTE)
    ax.annotate('',xy=(1.29,-.31),xytext=(.26,-.31),arrowprops=dict(arrowstyle='-|>',lw=1.25,color=INK))
    ax.text(.78,-.56,'+X 前进',ha='center',fontsize=9.5)
    label(f,.238,.126,'两条净运动方向相差 148.2°',11.3,INK,1,'center')
    for j,(key,y,title) in enumerate([('bx',.496,'机体 X'),('bz',.229,'机体 Z')]):
        ax=f.add_axes([.543,y,.392,.198]);decorate(ax)
        ax.axhline(0,c=NOTE,lw=.75)
        for num,c,offset in [('14',BLUE,-.055),('11',TEAL,.055)]:
            for level in 'HL':
                v=data[level+num]['full'];u=np.array(v['cycles'])[:,2+j]
                high=level=='H';t=np.arange(1,len(u)+1)+offset
                ax.plot(t,u,ls='-' if high else (0,(3,2)),marker='o' if high else 's',
                    markersize=6,mfc=c if high else 'white',mec=c,lw=1.55,c=c,markeredgewidth=1.3)
        ax.set_ylabel(title+'  /  mm 每周期',fontsize=9.5)
        ax.set_xlim(.6,6.39);ax.set_xticks(range(1,7));ax.set_ylim([(-.29,.65),(-.063,.181)][j])
        if j:ax.set_xlabel('驱动周期',labelpad=5)
    label(f,.731,.125,'空心方块为粗网格，实心圆为原网格',10.2,NOTE,0,'center')
    foot(f,'左侧两组驱动不同。右侧原网格峰值分别为自重的 12.84 和 18.88 倍，都超过原定筛选线。','019 A   ·   形态未改')
    export(f,name);saved()
def radius():
    table=rows(OUT/'geometry_calibration.csv')
    q=read(OUT/'reference_017B.json')
    assert len(table)==30 and all(v['feasible']=='True' for v in table)
    y=np.array([float(v['rms_um']) for v in table]).reshape(10,3)
    ratio=y[:,2]/y[:,1]
    summary=dict(median=np.median(y,axis=0),lo=y.min(0),hi=y.max(0),unchanged=int(sum(float(v['fraction'])==1 for v in table[2::3])),
        ratio_median=np.median(ratio),ratio_max=ratio.max(),ratio_min=ratio.min(),geometry_only=True)
    put(OUT/'calibration_stats.json',summary)
    name='11_radius_control'
    saved=cached(name,[sha(Path(__file__)),sha(OUT/'geometry_calibration.csv'),sha(OUT/'reference_017B.json')])
    if not saved:return
    f=plate('名义半径翻倍，实际改形幅度中位数增加 44%','左图为 019 A 的几何可行性测试。右图回读历史原网格配对，使用相同的位移度量。右侧仅作改形尺度参考。',11,'MAG-018   /   步幅')
    label(f,.067,.79,'本轮  ·  五个形态模态，各取正负两向',13,INK,1)
    label(f,.539,.79,'017B  ·  保持旧角度，只更换形状',13,INK,1)
    ax=f.add_axes([.093,.274,.345,.425]);decorate(ax)
    ax.set_xlim(4,26);ax.set_xticks([6,12,18,24]);ax.set_ylim(0,27)
    ax.plot([4,26],[4,26],ls=':',lw=.9,c=NOTE)
    for u in y:ax.plot([6,12,24],u,marker='o',markersize=4.2,lw=1.3,c=BLUE if u[2]>20 else RED if u[2]<14 else TEAL,alpha=.66)
    for u,s,c in [(23.6,'4 个方向',BLUE),(17.5,'3 个方向',TEAL),(12.7,'3 个方向',RED)]:
        ax.text(23.3,u+1.37,s,c=c,ha='right',fontsize=9.5,weight='bold',bbox=dict(fc='white',ec='none',alpha=.9,pad=.5))
    ax.set_xlabel('设定半径  /  μm',labelpad=8);ax.set_ylabel('实际表面位移 RMS  /  μm')
    label(f,.066,.15,'12 μm 所有方向均可行，24 μm 有 6 个方向缩步。',10.1,NOTE)
    ax=f.add_axes([.56,.274,.353,.425]);decorate(ax)
    g=np.array(q['cycle_gains'])*1.e3
    ax.bar(range(1,5),g,color=TEAL,width=.51)
    for i,a in enumerate(g,1):ax.text(i,a+1.1,f'+{a:.2f}',ha='center',fontsize=10.4,c=TEAL,weight='bold')
    ax.set_xticks(range(1,5));ax.set_ylim(0,40)
    ax.set_xlabel('末四个计分周期',labelpad=8);ax.set_ylabel('相对 R3 的净步长增量  /  μm')
    label(f,.535,.15,f"实际 RMS {q['geometry']['rms_um']:.2f} μm，平均多走 {1000*q['shape_gain']:.2f} μm/周期。",10.1,NOTE)
    foot(f,'几何测试没有动力学结果。右图给出单个历史改形实例，不能用来预测当前球磁场下的收益。','R3 → R4 形状   ·   R3 角度')
    export(f,name);saved()
if __name__=='__main__':
    motion(screen_review());radius()
