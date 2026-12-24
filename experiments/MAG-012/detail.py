"""Independent readback of observed changes for the one local comparison.
This module is offline only. It has no access to an optimization loop.
"""
from analyze import fields,trajectory,designs,table,read,OUT,X,Y,Z,rigid,np
from plots import plt,finish,ink
from shape import surface_displacement,deriv,interp
from matplotlib.colors import SymLogNorm
from matplotlib.colors import LinearSegmentedColormap

def bottom(t):
    f=fields(t)[0]
    pos=f>0
    j=pos.argmax(axis=1)
    a,c=np.indices(j.shape)
    hi=f[a,j,c];lo=f[a,j-1,c]
    y=Y[j-1]+(Y[j]-Y[j-1])*(-lo)/np.where(hi==lo,1.,hi-lo)
    q=designs(t)['Q'][1]
    hole=(np.abs(X[:,None]-q[0])<=3)&(np.abs(Z[None,:]-q[2])<=4)
    y[~pos.any(axis=1)|hole]=np.nan
    return y

def main():
    base='3163_019';tags=[base,base+'_joint',base+'_gradient']
    fig,ax=plt.subplots(3,2,figsize=(13,8.6))
    fig.subplots_adjust(left=.07,bottom=.11,top=.88,right=.9,hspace=.61,wspace=.16)
    colors=LinearSegmentedColormap.from_list('deviation',['#3c4395','#d2dafa','#f9f8ee','#f7b67f','#ab331c'])
    ref=bottom(base)
    x0,z0=np.meshgrid(X,Z,indexing='ij')
    pts=np.column_stack([x0.ravel(),ref.ravel(),z0.ravel()])
    mask=np.isfinite(pts[:,1])
    shape=fields(base)[0]
    grad=np.column_stack([interp(v,pts[mask]) for v in deriv(shape)])
    mask[mask]=grad[:,1]>.45*np.linalg.norm(grad,axis=1)
    changes=[];byphase=[];loads={}
    for j,t in enumerate(tags):
        for ground in 'HL':
            q=trajectory(t+'_3'+ground)
            dm=np.diff(q['cm'][160:,0]).reshape(4,4,10)
            F=q['patch'][160:320].reshape(4,4,10,17,4)
            for seg in range(4):
                d=dm[:,seg]
                f=F[:,seg].sum(axis=(0,1))
                f=f/f.sum()
                u=d.clip(min=0).sum(1);v=(-d).clip(min=0).sum(1)
                np.testing.assert_allclose(u-v,d.sum(1),atol=1e-12)
                byphase.append(dict(id=t,ground=ground,quarter=seg+1,forward=u.mean(),retreat=v.mean(),
                    net=(u-v).mean(),cycle_net=(u-v),patch_share=f))
                if seg==2:loads[t,ground]=f
        if not j:continue
        delta=np.full(len(pts),np.nan)
        delta[mask]=surface_displacement(shape,fields(t)[0],pts[mask])
        shift=delta.reshape(ref.shape)
        col=j-1
        name=['联合扰动','梯度试更'][col]
        changes.append(dict(tag=t,down_mm=np.nanmax(shift),up_mm=-np.nanmin(shift),
               p95_mm=np.nanpercentile(abs(shift),95),rms_mm=np.sqrt(np.nanmean(shift**2))))
        for h in range(3):
            a=ax[h,col]
            if h==0:
                img=a.pcolormesh(X,Z,shift.T,shading='nearest',vmin=-.12,vmax=.12,cmap=colors)
                title=name+'   /   底面局部法向位移'
            else:
                g='HL'[h-1]
                delta=100*(loads[t,g]-loads[base,g])
                assert abs(delta.sum())<1.e-8
                img=a.pcolormesh(np.linspace(0,100,18),np.linspace(-12,12,5),delta.T,
                                  norm=SymLogNorm(linthresh=.4,vmin=-7,vmax=7),cmap=colors,linewidth=.25,edgecolors='white')
                title=name+'   /   '+('高摩擦' if g=='H' else '低摩擦')+'第三段承载变化'
            a.set(xlim=(0,100),ylim=(-12,12),yticks=[-12,-6,0,6,12])
            a.set_aspect('equal')
            a.set_title(title,loc='left',fontsize=11)
            if h==2:a.set_xlabel('参考 X / mm')
            if col==0:a.set_ylabel('参考 Z / mm')
            if col==1:
                cb=fig.colorbar(img,cax=fig.add_axes([.922,a.get_position().y0,.012,a.get_position().height]))
                if h>0:cb.set_ticks([-6,-1,0,1,6],labels=["−6","−1","0","1","6"])
                cb.set_label('向外为正 / mm' if h==0 else '份额差 / 百分点')
    table('surface_change',changes);table('phase_loads',byphase)
    finish(fig,'surface','相对亲代的底面改形与第三段支撑变化',
        '参考 XZ 等比例。首行仅取亲代朝下表面，去除底窗。其余两行按 17 × 4 片区汇总四周期内 180°–270° 的法向反力。色标为对称对数。')
    for row in changes:print(row)
    for g in 'HL':
        for t in tags[1:]:
            q=100*(loads[t,g]-loads[base,g])
            print(t,g,'x shares',np.round(q.sum(1),3),'max',round(q.max(),3),'min',round(q.min(),3))
def lineage():
    from visual import film
    if (OUT/'solid'/'3163_033_3L.json').exists():
        film([(t,t+'_3'+g) for t in ['3163_019','3163_033'] for g in 'HL'],
             'lineage.gif','三维谱系    上排为双芯亲代，下排为外层试探')
if __name__=='__main__':
    main()
    lineage()
