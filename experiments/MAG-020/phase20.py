"""Controlled comparison of opposite rotations, time-aligned by elapsed fraction of a cycle."""
from measure20 import support, metrics, OUT, savecsv, np, read, MET
from board20 import source
from shape20 import plt, a, label, save, INK, NOTE, GRID, TEAL, BLUE, Line2D, Rectangle
from art18 import RED
def binned(n):
    t,T,m,u=support(n)
    assert T==120
    nc=(len(t)-1)//T
    rows=[]
    for k in list(range(nc))+[-1]:
        for j in range(8):
            win=range(nc) if k<0 else [k]
            left=T*np.array(list(win))+j*15
            idx=(left[:,None]+np.arange(1,16)).ravel()
            total=t['N_by_W'][idx].sum()
            share=u['rear_W'][idx].sum()/total
            dX=t['X'][left+15]-t['X'][left]
            rows.append(dict(case=n,cycle='all' if k<0 else k+1,t0=j*15,t1=(j+1)*15,
                 mean_dX=dX.mean(),min_dX=dX.min(),max_dX=dX.max(),
                 rear_share=share,mean_force=total/len(idx),mean_pitch=t['pitch'][idx].mean(),
                 dPCB_Z=np.mean(u['pcb_Z'][left+15]-u['pcb_Z'][left])))
    assert np.isclose(sum(v['mean_dX'] for v in rows[-8:]),metrics(n)[0]['world_x'])
    return rows
def panel():
    source()
    rr=[binned(n) for n in ('L79','LC')]
    if (MET/'HC.json').exists():rr.append(binned('HC'))
    savecsv(OUT/'phase.csv',sum(rr,[]))
    f=a.plate('同一机身改变磁源转向，推进发生在哪个时段？',
         'K1    /    球心 (50, 0, −79) mm    /    粗网格四圈    /    各圈从相同的竖直磁矩开始，沿不同方向旋转。灰色短线为各圈范围。',4,'MAG-020   /   时序对照')
    for i,(n,key,c) in enumerate([('L79','原转向    +Z → +X',RED),('LC','反转    +Z → −X',TEAL)]):
        x=.08+i*.46
        f.add_artist(Line2D([x,x+.024],[.80,.80],transform=f.transFigure,lw=5,color=c))
        label(f,x+.04,.80,key,11.5,c,1)
        label(f,x+.24,.80,f"{metrics(n)[0]['world_x']:+.2f} mm / 圈",12,c,1)
    label(f,.065,.724,'A   每 15 ms 的净前进量',13,INK,1)
    label(f,.944,.724,'四圈均值    /    mm',10.3,NOTE,0,'right')
    ax=f.add_axes([.083,.438,.852,.235]);a.decorate(ax)
    centres=np.arange(7.5,120,15)
    for turn,(recs,c) in enumerate(zip(rr[:2],[RED,TEAL])):
        v=np.array([[a['mean_dX'],a['min_dX'],a['max_dX']] for a in recs[-8:]])
        z=centres+(-2.9 if not turn else 2.9)
        ax.bar(z,v[:,0],width=5.32,color=c,zorder=2)
        ax.vlines(z,v[:,1],v[:,2],lw=1.15,color='#394e63',zorder=4)
        for col in (1,2):ax.hlines(v[:,col],z-.67,z+.67,lw=1.05,color='#394e63',zorder=4)
    ax.set_xlim(0,120)
    ax.axhline(0,color=INK,lw=.8)
    ax.set_xticks(np.arange(0,121,15),[])
    ax.grid(axis='x',lw=.55,c=GRID)
    label(f,.065,.378,'B   后半部承担的支撑力占比',12.8,INK,1)
    label(f,.944,.378,'按时间段内的法向冲量计算',10.3,NOTE,0,'right')
    bx=f.add_axes([.083,.167,.852,.172]);a.decorate(bx)
    for row,c,marker in zip(rr[:2],[RED,TEAL],['s','o']):
        vals=[v['rear_share']*100 for v in row[-8:]]
        bx.plot(centres,vals,lw=2.1,marker=marker,ms=6.2,mfc=c,mec='white',c=c)
    bx.set(xlim=(0,120),xticks=np.arange(0,121,15),ylim=(-5,105),yticks=[0,50,100],yticklabels=['0%','50%','100%'])
    bx.set_xlabel('各圈内经过的时间 / ms',labelpad=4)
    bx.grid(axis='x',lw=.55,c=GRID)
    a.foot(f,'同一时间对应不同磁矩方向。前后半部的法向支撑分配可反映换载，单凭合力不能判定局部黏着或打滑。','COMSOL 6.1    /    L79 与 LC')
    save(f,'04_turn')
if __name__=='__main__':panel()
