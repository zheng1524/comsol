"""Static plots and films from the published light archive. No solver checkpoint reads."""
from evolution import *
import re

def pool():
    q=read(OUT/'qualified.json')
    return [t for g in q['order'].values() for t in g]

def events(t):
    r=result(t)
    row=dict(tag=t,passed_4T=result(t+'_pre')['valid'],passed_8T=r['valid'],reason=reasons(r))
    if r['J'] is None:
        i=int(re.search(r"'J', \d+, (\d+)",r['reason'])[1])
        return dict(**row,aborted_at_step=i,abort_T=i/5000)
    a=track(t)
    row.update({k:r[k] for k in ['J','det_min','det_max','penetration','hard_all','bond','up','port','weight_ratio','flight','cycles','forward','retreat']})
    for label,test in [('inversion',a['R'][:,4,1]<=0),('bond',a['stats'][:,3]>=1),
             ('penetration',a['stats'][:,2]>=.25),('det',(a['stats'][:,0]<=.5)|(a['stats'][:,1]>=1.6))]:
        row['first_'+label+'_T']=np.argmax(test)/40 if test.any() else None
    return row

def progression():
    rows=[events(t) for t in pool()]
    table(OUT/'qualification.csv',rows)
    p=Page(1450,259+113*len(rows),'从 4T 到 8T，哪些条件先失效','舱轴的竖直分量    ·    低于 0 时标红','06    追踪初形')
    x0=256;w=632
    p.text(23,123,'构型    /    初筛名次',16,INK,True)
    p.text(932,123,'第一次倒向',16,INK,True)
    p.text(1070,123,'占据点穿透',16,INK,True)
    p.text(1205,123,'黏结错位',16,INK,True)
    p.text(1324,123,'J 诊断值',16,INK,True)
    for i in range(5):p.text(x0+i*w/4,123,str(i+4)+' T',14,MUTE,False,'mm')
    for i,r in enumerate(rows):
        t=r['tag'];y=189+i*113
        p.text(23,y-14,t+'    /    '+str(read(OUT/'qualified.json')['order'][t[1]].index(t)+1),18,INK,True)
        p.text(23,y+17,r['reason'],13,RED)
        p.line([(17,y+57),(1432,y+57)])
        if 'abort_T' in r:
            x=x0+(r['abort_T']-4)*w/4
            p.dot(x,y,6,RED)
            p.text(x+16,y,'%.4f T   形变行列式越过积分保护界限，后续无数据'%r['abort_T'],16,RED,True)
            continue
        a=track(t)['R'][160:,4,1]
        p.rect(x0,y-39,w,78,BG);p.line([(x0,y),(x0+w,y)],MUTE)
        for j in range(1,4):p.line([(x0+w*j/4,y-39),(x0+w*j/4,y+39)])
        for j in range(160):
            p.line([(x0+j*w/160,y-a[j]*37),(x0+(j+1)*w/160,y-a[j+1]*37)],RED if min(a[j:j+2])<=0 else TEAL,2)
        for x,z in zip((932,1070,1205,1324),('first_inversion_T','penetration','bond','J')):
            s=r[z]
            p.text(x,y,'—' if s is None else ('%.3f T'%s if x==932 else ('%+.4f'%s if x==1324 else '%.3f'%s)),16,RED if x==932 else INK,True)
    p.text(23,p.h-62,'首次倒向按每周期 40 帧定位。穿透与黏结为积分全程峰值，单位 mm。J 的单位为 mm/周期，失效轨迹仅用于检查。',16,MUTE)
    p.text(23,p.h-29,'积分保护与验收门槛不同。中断位置显示触发保护的时间，没有用初筛值外推。',15,MUTE)
    p.save(ART/'timeline.png')

def animation():
    tags=[t for t in pool() if result(t)['J'] is not None]
    data=[(t,prepare(OUT,t)) for t in tags]
    save(ART/'baselines.gif',data,3,2,'初形续算   /   六件有完整记录的样本',small=True)

def space(tags,name):
    p=Page(1470,222+206*len(tags),'承载与弯曲的时空分布','横轴 4T 至 8T    ·    纵轴为参考长度上的 16 段，+X 向上','07    运动诊断')
    for x,title in [(200,'曲率变化    /    ±0.08 mm⁻¹'),(840,'法向载荷份额    /    0 至 100%')]:
        p.text(x,120,title,17,INK,True)
    for i,t in enumerate(tags):
        a=track(t);r=result(t)
        y=157+i*206
        p.text(25,y+40,t,16,INK,True)
        p.text(25,y+75,'悬空 %.1f%%'%(r['flight']*100),14,MUTE)
        p.text(25,y+111,'J   %+.4f'%r['J'],14,RED)
        v=a['force'][:-1,0];flight=v<.01*r['mg']*.00981
        for j,b in enumerate([a['kappa'][:-1].copy(),a['length'][:-1]/v[:,None].clip(1e-15)]):
            b[flight]=np.nan
            x=200+640*j
            p.bitmap(x,y,588,148,heat(b.T[::-1],hi=1 if j else .08,signed=not j),Image.Resampling.NEAREST)
            for k in range(5):
                z=x+k*147
                p.line([(z,y),(z,y+148)])
                p.text(z,y+166,str(k+4)+'T',13,MUTE,False,'mm')
    p.text(23,p.h-32,'白色表示支承低于自重的 1%。曲率相对静止初形，红正蓝负，超界饱和。载荷越高绿色越深。未对失效样本解释传播相位。',16,MUTE)
    p.save(ART/(name+'_space.png'))

def cycles(tags):
    rows=[]
    for t in tags:
        r=result(t)
        if r['J'] is None:continue
        for j,(s,pos,neg) in enumerate(zip(r['cycles'],r['forward'],r['retreat'])):
            rows.append(dict(tag=t,start_T=4+j,end_T=5+j,forward_mm=pos,backward_mm=neg,net_mm=s,J=r['J'],valid=r['valid']))
    table(OUT/'cycles.csv',rows)

if __name__=='__main__':
    progression()
    space([t for t in pool() if result(t)['J'] is not None],'baseline')
    cycles(pool())
    animation()
