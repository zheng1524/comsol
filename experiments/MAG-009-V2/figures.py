"""One aligned board per independent start. Quantitative color keys included."""
import csv
from mapping import read
import numpy as np
from drawing import (Page,design,shape,scene,raw_response,normal_step,section,overlay,legend,ramp,
                     OUT,INK,MUTE,TEAL,NEG,POS,CASE,BODY,BG,WHITE,LINE,PIXELS)

LEFT=213
COL=458
Y=219
HEIGHT=[235,235,146,168,370,370,150,164]
INFO=[
    ('外形','三维正交投影','相同尺度'),
    ('内部','外壳透明显示','舱及双芯'),
    ('纵剖','XY   ·   Z = 0','含贯通底窗'),
    ('横剖','YZ   ·   X / mm','7    /    24    /    39'),
    ('原始灵敏度','上一步的梯度','仰视包络  /  内部'),
    ('实际法向位移','本次相对前一步','仰视包络  /  内部'),
    ('实际轮廓','初形与本步叠加','Z = 0   ·   原比例'),
    ('累计形变','初形与本步叠加','子午线差值 × 4')]
def load_rows(name,n):
    with (OUT/'residuals.csv').open(encoding='utf-8-sig') as f:
        ratios={r['tag']:r['ratio'] for r in csv.DictReader(f) if r['part']=='all'}
    rows=[]
    for j in range(n+1):
        tag=name+'_'+str(j)
        q=design(tag)
        a=shape(name,q)
        score=read(OUT/'runs'/(tag+'.json'))
        if j:
            rec=read(OUT/'updates'/(tag+'.json'))
            b=design(rec['base'])
            grad=np.array(read(OUT/'gradients'/(rec['base']+'.json'))['g'])
            raw=raw_response(name,b,grad)
            geom=shape(name,b)
            dn=normal_step(name,geom,a)
            lim=[abs(v).max() for v in raw]
            raw=[v/max(1e-12,t) for v,t in zip(raw,lim)]
            cert=rec['certificate']
            ratio=ratios[tag]
        else:
            cert=read(OUT/'hard_check.json')[name]
            rec=raw=geom=dn=ratio=None
        rows.append(dict(tag=tag,q=q,a=a,J=score['J'],cert=cert,rec=rec,raw=raw,
                         geom=geom,dn=dn,ratio=ratio))
    return rows

def summary(page,x,y,data,kind):
    page.box(x-199,y-147,398,294,BG,11)
    X=x-168
    if kind==4:
        page.text(X,y-115,'预测与整段复算',20,INK,True)
        page.text(X,y-81,'各步相对前一步的增益  ·  mm/周期',16,MUTE)
        for i,r in enumerate(data[1:]):
            dy=y-40+i*53
            page.text(X,dy+7,'0'+str(i+1),17,INK,True)
            for j,key,c in [(0,'predicted',NEG),(1,'delta',TEAL)]:
                v=r['rec'][key]
                page.box(X+39,dy+15*j,abs(v)*1350,9,c,3)
                page.text(X+272,dy+15*j+4,f'{v:+.4f}',14,c,True)
        legend(page,X,y+119,[(NEG,'预测'),(TEAL,'复算')])
    else:
        page.text(X,y-115,'分件最大法向位移',20,INK,True)
        page.text(X,y-81,'每一步均用同一色标  ·  mm',16,MUTE)
        for i,label in enumerate(['外形','正芯','负芯','刚舱']):
            dy=y-34+40*i
            page.text(X,dy,label,16,INK)
            for j,r in enumerate(data[1:]):
                v=abs(r['dn'][i]).max()
                xx=X+88+91*j
                if not i:page.text(xx,y-57,'0'+str(j+1),13,MUTE)
                page.text(xx,dy,f'{v:.4f}',17,INK,True)
                page.box(xx,dy+14,74,4,LINE)
                page.box(xx,dy+14,min(v/.22,1)*74,4,TEAL)
        page.text(X,y+121,'各列数值为绝对值峰值，颜色保留正负。',15,MUTE)

def board(name,n):
    data=load_rows(name,n)
    width=LEFT+COL*len(data)+23
    end=Y+sum(HEIGHT)
    page=Page(width,end+156)
    page.box(0,0,width,99,INK)
    page.text(27,31,'MAG 009   /   V2      +      3D IMPLICIT DESIGN',15,'#94DBD4',True)
    page.text(26,67,f'{name}    从质心位移到边界更新',29,WHITE,True)
    page.text(width-28,37,'8T   /   μ = 0.55   /   +X 向右',18,WHITE,True,'rm')
    page.text(width-28,71,'净步长 J   ·   第 4T 至 8T   ·   mm/周期',17,'#BAD0D9',False,'rm')
    page.box(0,99,width,120,BG)
    page.text(26,134,'标准网格',21,INK,True)
    page.text(26,165,'480 单元',17,MUTE)
    page.text(26,192,'同相位计分',17,MUTE)
    page.box(0,Y,LEFT,end-Y,BG)
    yy=Y
    for i,h in enumerate(HEIGHT):
        cy=yy+h/2
        page.line([(20,yy),(width-22,yy)])
        yoff=70 if i in [4,5] else 29
        a,b,c=INFO[i]
        page.text(26,cy-yoff,a,22,INK,True)
        page.text(26,cy-yoff+34,b,16,MUTE)
        page.text(26,cy-yoff+60,c,16,MUTE)
        if i==4:
            ramp(page,26,cy+22,'−1   内收','外扩   +1')
            page.text(26,cy+78,'每件按自身峰值归一',14,MUTE)
        if i==5:
            ramp(page,26,cy+22,'−0.22','+0.22')
            page.text(26,cy+78,'单位  mm',15,MUTE)
        yy+=h
    for j,r in enumerate(data):
        cx=LEFT+COL*(j+.5)
        rec=r['rec']
        J=r['J']
        status='初形' if j==0 else f'第 {j} 步   ·   '+('接受' if rec['accept'] else '拒绝')
        page.text(cx,126,status,18,INK,True,'mm')
        page.text(cx,162,f'{J:+.4f}',32,TEAL if J>0 else '#A4401F',True,'mm')
        if j:
            sub=f"实测 ΔJ  {rec['delta']:+.4f}     |     预测  {rec['predicted']:+.4f}"
        else:sub='独立起点    /    累计增量为零'
        page.text(cx,198,sub,16,MUTE,False,'mm')
        page.line([(cx-COL/2,112),(cx-COL/2,end)])
        yy=Y
        a=r['a']
        q=r['q']
        for i,h in enumerate(HEIGHT):
            cy=yy+h/2
            if i in [0,1]:scene(page,name,a,cx,cy,'shell' if i==0 else 'ghost')
            if i==2:section(page,name,q,cx,cy,'z',0.)
            if i==3:
                for dx,k in [(-149,7),(0,24),(149,39)]:
                    section(page,name,q,cx+dx,cy-10,'x',float(k))
                    page.text(cx+dx,cy+66,f'X = {k}',14,MUTE,False,'mm')
            if i in [4,5]:
                if not j:summary(page,cx,cy,data,i)
                else:
                    v=r['raw'] if i==4 else [t/.22 for t in r['dn']]
                    scene(page,name,r['geom'],cx,cy-87,'shell',v)
                    scene(page,name,r['geom'],cx,cy+87,'inside',v)
            if i==6:
                if j:section(page,name,q,cx,cy,'z',0.,True)
                else:
                    legend(page,cx-180,cy-20,[(INK,'初形'),(POS,'实际轮廓 × 1')])
                    page.text(cx-180,cy+20,'包含舱底开口，重合处以橙色显示。',16,MUTE)
            if i==7:
                if j:overlay(page,name,q,cx,cy)
                else:
                    legend(page,cx-180,cy-34,[(INK,'初形'),(POS,'累计变化 × 4')])
                    page.text(cx-180,cy+4,'仅此行放大位移，形状可能相交。',16,MUTE)
                    page.text(cx-180,cy+34,'实际包覆见上方纵剖和横剖。',16,MUTE)
            yy+=h
        c=r['cert']
        page.text(cx,end+24,'正芯 / 负芯体积   %.1f  /  %.1f  mm³'%tuple(c['core_vol_mm3']),16,INK,True,'mm')
        page.text(cx,end+52,'最小覆胶   %.3f mm'%min(c['cover_mm'])+
                  (('     |     六模式外 RMS 占比   %.1f%%'%(100*float(r['ratio']))) if r['ratio'] else ''),15,MUTE,False,'mm')
    page.line([(20,end),(width-20,end)])
    page.line([(20,end+76),(width-20,end+76)])
    legend(page,25,end+113,[(BODY,'PVA'),(NEG,'−X 磁芯'),(POS,'+X 磁芯'),(CASE,'刚舱')])
    page.line([(width-166,end+111),(width-166+PIXELS*10,end+111)],INK,4)
    page.text(width-23,end+111,'10 mm',14,INK,True,'rm')
    page.text(width-199,end+112,'几何与仿真结果   ·   未试制',15,MUTE,False,'rm')
    path=OUT/(name+'.png')
    page.final().save(path)
    print(path,flush=True)

if __name__=='__main__':
    board('U0',3)
    board('H12p',1)
