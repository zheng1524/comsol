"""Orthographic projection of the undeformed shape and actual rigid markers."""
from shape_e import *
from metrics_e import unpack
def body(name='H0'):
    style();g,*_=unpack(name)
    pose,fields,meta=m.restore(name)
    a=[surface(f) for f in fields]
    bounds=geom_bounds(.3,[a[0].reshape(-1,3)@view(1)])
    pic,orig=render(a,1,bounds)
    fig=plt.figure(figsize=(11.5,3.8))
    ax=fig.add_axes([0,0,1,1])
    ax.imshow(pic,origin='lower',extent=bounds)
    for i,k in enumerate(orig):outline(ax,k,bounds,[GREY,'#045549','#975211'][i],lw=.76)
    coords={}
    for key,clr in [('pcb',BLUE),('battery','#7868a3')]:
        z=(g[key+'_markers_mm']@view(1))[:,:2]
        h=ConvexHull(z)
        ax.fill(*z[h.vertices].T,color=clr,alpha=.68,lw=0)
        ax.plot(*z[np.r_[h.vertices,h.vertices[0]]].T,c=clr,lw=1)
        coords[key]=z.mean(0)
    for i in (1,2):coords[str(i)]=(a[i].reshape(-1,3)@view(1))[:,:2].mean(0)
    x,X,y,Y=bounds
    labels=[('pcb','PCB',BLUE,.12,False),('battery','电池','#63538c',.22,True),
            ('1','芯 1    +45.47°',GREEN,.51,True),('2','芯 2    −153.69°','#9a620a',.78,False)]
    for k,label,c,scale,top in labels:
        pos=coords[k]
        q=x+(X-x)*scale;u=Y+1.7 if top else y-1.8
        ax.plot([pos[0],q],[pos[1],u],c=c,lw=.86)
        ax.scatter(*pos,s=20,fc='white',ec=c,zorder=5)
        ax.text(q,u+(.4 if top else -.4),label,c=c,fontsize=13,ha='center',va='bottom' if top else 'top',weight='bold')
    ax.plot([X-10,X],[Y+1.8]*2,lw=2,c=INK)
    ax.text(X-5,Y+2.4,'10 mm',ha='center',fontsize=10)
    ax.set_xlim(x-2,X+2);ax.set_ylim(y-4,Y+4)
    blank(ax);fig.savefig(S/'reference'/'body.png',dpi=154);plt.close(fig)
if __name__=='__main__':body()
