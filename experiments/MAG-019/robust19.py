"""Diagnostic figure. Old trajectories and the first two new runs only."""
from motion19 import np,OUT,rows
from evidence19 import plate,label,foot,export,Line2D,BLUE,RED,GRID,NOTE,INK,decorate,TEAL
def draw():
    q=rows(OUT/'temporal_sampling.csv')
    def val(k):
        return {r['name']:float(r['forward_ratio'])*100. for r in q if r['batch']=='MAG018'
                and (r['mode']=='ends' if k==0 else int(r['stride_ms'])==k)}
    a,b=val(1),val(0)
    order=sorted(a,key=a.get)
    assert len(order)==73 and set(a)==set(b)
    idx=np.arange(1,len(order)+1);x=np.array([a[n] for n in order]);y=np.array([b[n] for n in order])
    assert (sum(x>=25),sum(y>=25))==(9,44)
    f=plate('两个容易改变结论的选择', '左图复算 73 条历史轨迹的前进利用率。右图保持首对 COMSOL 运动不变，只调整几何模型中测量方向的固定安装角。',5,'MAG-019  /  敏感性')
    label(f,.055,.793,'仅看整圈终点，会漏掉圈内摇摆',13.3,INK,1)
    label(f,.53,.793,'只改变探头安装角，覆盖排名就会反转',13.3,INK,1)
    for x0,c,t in [(.059,TEAL,'每 1 ms 取样'),(.236,NOTE,'仅每周期末取样'),(.538,BLUE,'B05'),(.654,RED,'B03')]:
        f.add_artist(Line2D([x0,x0+.022],[.735,.735],color=c,lw=2.4,transform=f.transFigure))
        label(f,x0+.031,.734,t,10.4,c,1)
    left=f.add_axes([.1,.287,.36,.395]);right=f.add_axes([.578,.287,.366,.395])
    for ax in (left,right):decorate(ax)
    left.vlines(idx,x,y,colors=GRID,lw=.9)
    left.scatter(idx,y,s=16,c=NOTE,lw=0);left.scatter(idx,x,c=TEAL,s=15,lw=0)
    left.axhline(25,c=INK,lw=1,ls='--')
    left.set(xlim=(-1,75),ylim=(-106,106),yticks=[-100,-50,0,25,50,100],xticks=[1,18,36,54,73],
          xlabel='按 1 ms 结果从低到高排列的轨迹',ylabel='前进净位移 / 平面路程   (%)')
    m=rows(OUT/'mounting.csv')
    for n,c in [('P01',BLUE),('P02',RED)]:
        r={int(p['degrees']):float(p['coverage']) for p in m if p['name']==n and p['batch']=='MAG019'}
        right.plot(list(r),list(r.values()),c=c,lw=2)
        right.scatter([0,18],[r[0],r[18]],s=34,edgecolors='white',linewidths=.8,c=c,zorder=5)
    for k in (0,18):right.axvline(k,c=NOTE,lw=.9,ls=':',zorder=0)
    right.set(xlim=(-20,20),ylim=(0,7.2),xticks=[-20,-10,0,10,18],yticks=[0,2,4,6],
                 xlabel='相对 PCB 法线的前倾角   (°)',ylabel='30 mm 目标带的稳定覆盖   /   mm')
    label(f,.057,.162,'前进利用率达到 25% 的轨迹从 9 条变成 44 条。',11,INK,1)
    label(f,.057,.119,'改用 4 ms 取样仍为 9 条，最大差 0.21 个百分点。',10,NOTE)
    label(f,.532,.162,'0° 时 B05 领先 0.78 mm，18° 时 B03 领先 1.82 mm。',10.8,INK,1)
    label(f,.532,.119,'两者同角度，采样窗口均为 6 ms。圆点标出这两个设置。',10,NOTE)
    foot(f,'旧工况包含不同构型和网格，数量不表示成功概率。探头角度只用于几何回放，尚未进行硬件验证。','COMSOL  /  轨迹重算')
    export(f,'05_sensitivity')
if __name__=='__main__':draw()
