"""Quantitative traces from 4T. A shared scale in each column."""
from views17 import *
from choose17 import TAGS
def chart():
    ids=read(HERE/'study'/'selection.json')['recommended']
    data=[(read(OUT/'results'/(k+'.json')),load(OUT/'tracks'/(k+'.npz'))) for k in ids]
    n=len(data);step=145;w=1580;h=221+n*step
    im=Image.new('RGB',(w,h),'white');d=ImageDraw.Draw(im)
    d.rectangle((0,0,w,84),fill=INK)
    text(d,24,31,'同一磁场相位下的推进与承载',29,'white',True)
    text(d,25,65,'横轴从 4T 到 8T，每个竖线间隔一周期。每列纵轴统一，曲线由 3 ms 采样点连接。',17,'#c1dedf')
    for x,v in [(22,'构型 / D'),(248,'ΔX   ·   mm'),(677,'ΔZ   ·   mm'),(1034,'法向支撑 / 自重'),(1403,'弱承载点')]:text(d,x,117,v,20,INK,True)
    lim=max(16,int(np.ceil(max(np.max(y['cm'][160:,0]-y['cm'][160,0]) for _,y in data))))
    zlim=max(.3,np.ceil(10*max(np.max(abs(y['cm'][160:,2]-y['cm'][160,2])) for _,y in data))/10)
    lmax=max(2,int(np.ceil(max(np.max(y['load'][160:]) for _,y in data))))
    for i,(r,y) in enumerate(data):
        top=147+i*step;base=top+117
        d.rectangle((0,top,w,top+step-2),fill=PAPER if i%2==0 else '#fafcfc')
        color={'B':'#146183','N':'#007a67','history':'#924e31'}[r['group']]
        text(d,24,top+28,r['id'],21,INK,True)
        text(d,24,top+64,TAGS[r['mode']]+'磁向',16,NOTE)
        text(d,24,top+101,f"{r['D']:.3f} mm/周期",20,color,True)
        delta=y['cm'][160:]-y['cm'][160];L=y['load'][160:]
        for left,width,v,minv,maxv,ref in [(247,365,delta[:,0],-1,lim,0),(676,286,delta[:,2],-zlim,zlim,0),(1034,320,L,0,lmax,1)]:
            def pos(u):return base-(u-minv)/(maxv-minv)*100
            for k in range(5):
                x=left+width*k/4
                d.line((x,top+15,x,base),fill='#d0dee3',width=1)
            for u in (minv,maxv):
                text(d,left-9,pos(u),f'{u:g}',14,NOTE,False,'rm')
            d.line((left,pos(ref),left+width,pos(ref)),fill='#a6bac5')
            xs=np.linspace(left,left+width,len(v))
            d.line(list(zip(xs,pos(v))),fill=color,width=3,joint='curve')
            if left!=1034:
                for x,j in zip(xs[::40],pos(v[::40])):d.ellipse((x-3,j-3,x+3,j+3),fill=color)
            else:
                for x in xs[:-1][L[:-1]<.1]:d.line((x,base+4,x,base+11),fill='#d46a29',width=2)
        text(d,1410,top+43,str(r['weak_samples'])+' / 160',22,INK,True)
        text(d,1410,top+82,f"峰值 {r['peak_support']:.2f} 倍",16,NOTE)
    text(d,24,h-36,'点标出同相位整周期位置。橙色短线表示该时刻支撑低于 0.1 倍重，不能单凭弱承载判为离地。',18,NOTE)
    im.save(FIG/'motion.png')
HERE=ROOT.parent
if __name__=='__main__':chart()
