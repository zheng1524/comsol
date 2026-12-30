"""Three self-contained, editable plates from the original meshes and signed trajectories."""
from art18 import *
N='OAPQF'
A={};V={};T={}
for n in N:
    p,A[n]=historic(n)
    V[n],T[n]=oldrun(n)
    if n!='O':assert p==pose
    else:pose=p
d=lambda n:V[n]['D4_mm']
z=lambda n:V[n]['drift2_mm2']
def shape():
    f=plate('三次梯度更新，净步长增加 52.5%',
        '从同一初形出发，先沿推进梯度改形，再做两轮风险修正。充磁角与两件刚性部件的位置保持固定。',1)
    for j,k in enumerate('OAPQ'):
        x=.042+j*.234
        label(f,x,.811,k+'    '+['原始构型','推进优化','第 1 轮修正','第 2 轮修正'][j],12,COL[k],1)
        label(f,x,.757,f'{d(k):.3f}',18,INK,1)
        label(f,x+.08,.753,'mm/周期',9.2,NOTE)
        if j:label(f,x-.026,.812,'→',14,NOTE,0,'center')
        ax=f.add_axes([x-.004,.565,.22,.177])
        robot(ax,A[k],pose)
    for j,(s,c) in enumerate(zip(['软体外壳','磁芯 1','磁芯 2','电池','PCB'],BODY+['#8e66ab','#2f5e8a'])):
        x=.049+j*.118
        label(f,x,.552,'■',13,c);label(f,x+.019,.551,s,10)
    label(f,.672,.552,'原始比例',9.5,NOTE)
    ln=.22*10./80
    f.add_artist(Line2D([.755,.755+ln],[.552,.552],color=INK,lw=2,transform=f.transFigure))
    label(f,.79,.552,'10 mm',9.5,NOTE)
    rule(f,.515)
    label(f,.042,.471,'材料在哪里增减',13,INK,1)
    label(f,.218,.471,'在上一步的三维表面着色，从下方观察。蓝色收缩，橙色外扩。',10,NOTE)
    key(f,.755,.472,.154,180);label(f,.928,.478,'μm',10,NOTE)
    for j,(a,b) in enumerate(zip('OAP','APQ')):
        x=.067+.30*j
        label(f,x+.138,.409,a+'  →  '+b+'      '+f'{d(b)-d(a):+.3f} mm/周期',11,INK,1,'center')
        ax=f.add_axes([x,.231,.275,.175])
        robot(ax,A[a],None,[0],A[b],180,True)
        ax=f.add_axes([x,.094,.275,.15])
        robot(ax,A[a],None,[1,2],A[b],180,True)
        ax.set_xlim(-21,53);ax.set_ylim(-12.5,12.5)
    label(f,.039,.319,'外壳',9.5,NOTE)
    label(f,.039,.165,'双芯',9.5,NOTE)
    foot(f,'色标为法向位移，采用对称非线性分级。双芯单列显示。步长为第 5–8 周期全质量质心的平均纵向净位移。')
    export(f,'01_morphology')
if __name__=='__main__' and 'shape' in sys.argv:shape()

def motion():
    f=plate('同样驱动六周期，修正件多走了 5.73 mm',
       '从磁场启动时刻对齐，逐帧追踪全质量质心。所有构型使用同一个 120 ms 旋转均匀场，前两周期无场。',2)
    label(f,.043,.803,'累计纵向位移',14,INK,1)
    label(f,.689,.803,'每个驱动周期走了多远',14,INK,1)
    ax=f.add_axes([.081,.23,.49,.478])
    ax.set_xlim(0,6);ax.set_ylim(-.55,18.8)
    ax.axvspan(2,6,fc='#eff7f5',zorder=-2)
    decorate(ax)
    ax.set_ylabel('累计净位移  /  mm',labelpad=9)
    ax.set_xlabel('从旋转开始计数的周期',labelpad=7)
    ax.set_yticks(np.arange(0,19,3));ax.set_xticks(range(7))
    ax.text(4,17.45,'末四周期计分窗',ha='center',c=TEAL,size=10)
    bx=f.add_axes([.719,.23,.229,.478])
    decorate(bx)
    bx.set_ylim(0,4.04);bx.set_xlim(.8,6.2)
    bx.set_yticks(range(5));bx.set_xticks(range(1,7))
    bx.set_ylabel('单周期净位移  /  mm',labelpad=6)
    bx.set_xlabel('驱动周期序号',labelpad=7)
    for j,n in enumerate('OAPQ'):
        c=COL[n];k=T[n];x=k['X_mm'][80:]-k['X_mm'][80];t=(k['ms'][80:]-240)/120
        label(f,.081+j*.144,.751,'━   '+dict(O='O  初形',A='A  推进优化',P='P  修正 1',Q='Q  修正 2')[n],10.8,c,1)
        ax.plot(t,x,lw=1.95,color=c)
        ax.scatter(t[40::40],x[40::40],s=22,c=c,ec='white',linewidth=.7,zorder=6,clip_on=False)
        end=x[-1]+[-.03,-.36,.0,.46][j]
        ax.plot([6,6.14],[x[-1],end],lw=.8,c=c,clip_on=False)
        ax.text(6.18,end,f'{x[-1]:.2f}',color=c,weight='bold',va='center',size=10.3)
        bx.plot(range(1,7),np.diff(x[::40]),lw=1.6,color=c,marker=['o','s','v','D'][j],ms=5,mec='white',mew=.6)
    for x,a,b in [(.086,'O','A'),(.393,'A','P'),(.706,'P','Q')]:
        label(f,x,.122,f'{a} → {b}',11,COL[b],1)
        label(f,x+.073,.122,f'六周期  +{V[b]["S6_mm"]-V[a]["S6_mm"]:.3f} mm',10.5,INK,1)
    foot(f,'每 3 ms 记录一次。圆点标出完整周期边界。首个驱动周期含磁场幅值渐增，六周期总量与末四周期平均值分列。')
    export(f,'02_travel')
def branches():
    f=plate('同一亲本，两种梯度方向改变推进与横漂的取舍',
       '从 A 出发，F 只提高净推进，P 同时修正风险方向，Q 延续修正路线。对照 F 与 P 的首次表面改动幅度相近。',3)
    label(f,.042,.806,'第一次更新的外壳位移',13,INK,1)
    label(f,.528,.806,'推进与横漂的共同变化',13,INK,1)
    label(f,.042,.753,'从下方观察，单位 μm',10,NOTE)
    key(f,.303,.754,.13,100)
    for j,k in enumerate('FP'):
        y=.671-.28*j
        label(f,.043,y,'A → '+k+('    仅推进' if j==0 else '    风险修正'),11.7,COL[k],1)
        label(f,.445,y,f'三表面 RMS   {[9.12,9.15][j]:.2f} μm',10.4,NOTE,0,'right')
        ax=f.add_axes([.05,y-.243,.384,.234]);robot(ax,A['A'],None,[0],A[k],100,True)
    ax=f.add_axes([.582,.25,.358,.472])
    decorate(ax);ax.grid(axis='x',color=GRID,lw=.48)
    ax.set_ylim(.056,.247);ax.set_xlim(2.91,4.44);ax.set_yticks([.06,.10,.14,.18,.22])
    ax.set_xticks([3.,3.3,3.6,3.9,4.2])
    ax.set_xlabel('末四周期平均净步长  /  mm',labelpad=8)
    ax.set_ylabel('横漂均方值  /  mm²',labelpad=8)
    ax.axhline(z('A'),ls='--',c=COL['A'],lw=.85)
    for a,b in [('A','F'),('A','P'),('P','Q')]:
        ax.annotate('',xy=(d(b),z(b)),xytext=(d(a),z(a)),arrowprops=dict(arrowstyle='-|>',shrinkA=5,shrinkB=6,lw=2,color=COL[b],mutation_scale=13))
    for k,tx,ty in [('A',-.036,.012),('F',-.032,.012),('P',-.046,-.014),('Q',.034,-.003)]:
        ax.scatter(d(k),z(k),s=87,c=COL[k],ec='white',lw=1,zorder=3)
        ax.text(d(k)+tx,z(k)+ty,k,weight='bold',c=COL[k],size=12)
    ax.text(3.42,.185,'步长 +35.0%    横漂 +117.3%',color=COL['F'],weight='bold',ha='center',size=10.5)
    ax.text(3.86,.071,'步长 +10.1%    横漂 −14.3%',color=COL['Q'],weight='bold',ha='center',size=10.5)
    label(f,.74,.127,'百分比均相对 A。Q 比 P 多一次更新。',10.2,NOTE,0,'center')
    foot(f,'横漂取相对第 4 周期末的 Z 位移平方均值。图中比较可测运动变化，不据此推断弱承载改善或整体稳定性。')
    export(f,'03_directions')
def ledger():
    archive=[]
    for k,parent in zip('OAPQF',['','O','A','P','A']):
        v=V[k]
        t=T[k]
        rec=stats(A[parent],A[k]) if parent else None
        archive.append(dict(name=k,parent=parent,source=read(DX/'inputs'/(k+'.json'))['tag'],
           sha=v['trace_sha'],S6=v['S6_mm'],D4=d(k),drift2=z(k),X8=t['X_mm'][-1],
           change_D=d(k)-d(parent) if parent else '',change_S6=v['S6_mm']-V[parent]['S6_mm'] if parent else '',
           peak_um=rec['peak']*1000 if rec else '',**{f'dx{j+1}':w for j,w in enumerate(v['cycles'])}))
    savecsv(OUT/'history.csv',archive)
if __name__=='__main__' and 'shape' not in sys.argv:
    ledger();motion();branches()
