"""Trace the deformation determinant and support through the measured first impact."""
from plots import *
from jacobian14 import QDIR
def draw():
    f,ax=plt.subplots(2,2,figsize=(12.4,7.35),layout='constrained')
    a,b,c,d=ax.ravel()
    for key,label,col,ls in [('reference019','原方案 019',coral,'-'),('hg019','只加沙漏控制',ochre,'--'),
                   ('mx019','联立求解 019',teal,'-'),('mx019A','联立求解 019 A',blue,'--')]:
        r=read(QDIR/(key+'_jacobian.json'))
        q=load(QDIR/(key+'.npz'))
        t=q['data'][:,0]*1000
        a.plot(t,[v['min_J'] for v in r],color=col,ls=ls,lw=1.9,label=label,marker='.',ms=4)
        b.plot(t,[v['min_dense_J'] for v in r],color=col,ls=ls,lw=1.85)
        d.plot(t,q['ratio'],color=col,ls=ls,lw=1.8)
        if key=='reference019':
            a.scatter(t[-1],r[-1]['min_J'],color=coral,zorder=5,s=28)
            a.annotate('49.625 ms',xy=(t[-1],r[-1]['min_J']),xytext=(31,.21),
                       color=coral,fontsize=10,arrowprops=dict(arrowstyle='->',color=coral))
    a.axhline(0,color=ink,lw=.75)
    a.set(title='全域最小行列式 J',ylim=(-.1,1.22),ylabel='J')
    a.legend(loc='upper right',fontsize=9,ncol=2)
    b.set(title='材料占比至少 1% 的积分点',ylabel='最小 J')
    d.set(title='落地与回弹的总支撑力',ylabel='支撑力 / 重力')
    for h in [a,b,d]:
        h.set(xlim=(30,90),xlabel='时间  (ms)')
        h.axvline(49.626,ls=':',lw=1,color=muted)
        h.grid(axis='y')
    m=read(QDIR/'model.json');z=np.array(m['octant_weights'])
    c.bar(np.arange(8),z,color=[coral if j==3 else steel for j in range(8)],width=.68)
    c.set(yscale='log',title='第 68 号单元的材料占比',xticks=np.arange(8),xlabel='积分点序号    红色为短算中先出现负值的位置',ylabel='材料体积分数',ylim=(1.e-14,1.e-4))
    c.grid(axis='y')
    finish(f,'impact','首轮落地复核    /    从局部失真到两件同条件短算')
if __name__=='__main__':draw()
