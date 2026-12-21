"""Plot only recorded displacements, independent predictions and measured reactions."""
from lab import *
from drawing import Page,INK,MUTE,NEG,POS,TEAL,CASE,BODY,BG,WHITE,YELLOW,LINE,legend,contours
from bearing import bearing
from compare import csvout
from PIL import Image

labels={'cores':'双芯','contact':'承载区外形','other':'其余外形','case':'电子舱'}
def labeled(w,h,number,title,right):
    p=Page(w,h)
    p.box(0,0,w,91,INK)
    p.text(28,25,'MAG 010    /    '+number,15,'#86DBCF',True)
    p.text(27,61,title,26,WHITE,True)
    p.text(w-26,53,right,17,WHITE,False,'rm')
    return p

def series(p,rect,datasets,ticks,span=None,unit='',times=(0,.25,.5,.75,1),bands=True,ref=0):
    x,y,w,h=rect
    if span is None:span=[min(ticks),max(ticks)]
    def yy(a):return y+h*(span[1]-a)/(span[1]-span[0])
    if bands:
        p.box(x,y,w,h,'#DEF3F1')
        p.box(x+.3*w,y,.625*w,h,'#FAEAE0')
    for z in ticks:
        p.line([(x,yy(z)),(x+w,yy(z))],MUTE if z==ref else LINE,.8)
        p.text(x-10,yy(z),f'{z:g}',13,MUTE,False,'rm')
    for i,t in enumerate(times):
        z=x+w*i/(len(times)-1)
        p.line([(z,y),(z,y+h)],LINE,.65)
        p.text(z,y+h+17,str(t),13,MUTE,False,'mm')
    for a,color in datasets:
        u=np.linspace(x,x+w,len(a))
        p.line(np.c_[u,yy(np.array(a))],color,2.4)
        p.dot(u[-1],yy(a[-1]),3.5,color)
    if unit:p.text(x+w,y-19,unit,14,MUTE,False,'rm')

def phase_board():
    forecast=read(OUT/'forecast.json')
    p=labeled(1320,1180,'01    /    U0 初形','两个时段分别指向哪些参数','40 帧 / 周期    ·    位移预算 0.060 mm')
    p.text(28,125,'基准轨迹的平均帧间位移',20,INK,True)
    p.text(691,125,'底面法向载荷沿长度的分布',20,INK,True)
    a=profile(xcm('U0_0'))
    series(p,(84,170,516,163),[(np.r_[a,a[0]]*1000,INK)],[-30,-20,-10,0,10],[-34,15],'μm / 帧')
    p.text(83,380,'前移窗   0–0.300 T 与 0.925–1 T',15,TEAL,True)
    p.text(368,380,'回退窗   0.300–0.925 T',15,POS,True)
    b=bearing('U0_0')
    z=b['load_x']
    for j,(v,col) in enumerate([(1-mask(),TEAL),(mask(),POS)]):
        u=np.average(z,weights=v,axis=0)
        if not j:aa=u
        else:bb=u
    ymax=np.ceil(max(aa.max(),bb.max())/5)*5
    series(p,(713,170,534,163),[(aa,TEAL),(bb,POS)],[0,ymax/2,ymax],unit='每 1 mm 分箱的平均力  /  mN',
           times=[.5,12.25,24,35.75,47.5],bands=False)
    legend(p,726,380,[(TEAL,'前移窗'),(POS,'回退窗')])
    p.text(1248,380,'参考坐标 X  /  mm',15,MUTE,False,'rm')
    p.line([(25,412),(1294,412)])
    p.text(28,446,'等位移下的预测增益',21,INK,True)
    p.text(1290,446,'每行按一个时段求方向，三格依次为两段贡献和净增益，单位 mm/周期',16,MUTE,False,'rm')
    header=['参数组','优化时段','前移窗 ΔF','回退窗 ΔR','整周期 ΔJ','主要几何变化']
    for x,h in zip([104,255,455,666,877,1133],header):
        p.text(x,494,h,16,MUTE,True,'mm')
    data=[]
    for i,g in enumerate(labels):
        for j,r in enumerate(forecast['entries'][g]):
            y=535+(i*2+j)*54
            chosen=forecast['selection'].get(g)==j
            p.box(26,y-24,1268,48,BG)
            p.text(104,y,labels[g],17,INK,True,'mm')
            p.text(255,y,('前移窗','回退窗')[j]+('  *' if chosen else ''),17,[TEAL,POS][j],True,'mm')
            pred=np.array(r['predictions'])[0]
            for x,v in zip([455,666,877],[*pred,sum(pred)]):
                color=TEAL if v>=0 else POS
                p.box(x-102,y-24,204,48,'#E2F4F0' if v>=0 else '#FBEDE7')
                p.text(x,y-3,f'{v:+.5f}',19,color,True,'mm')
                p.box(x-77,y+15,154*min(1,abs(v)/.04),4,color)
            q=r['pos']['geometry']
            if g=='cores':note='正芯  %+.2f mm³'%(r['pos']['cert']['core_vol_mm3'][0]-SEEDS['U0']['volumes'][0])
            elif g=='case':note='Y  %+.3f mm   Z 转 %+.2f°'%(q['pose'][1],np.degrees(q['pose'][5]))
            else:note='外扩 X %.1f   内收 X %.1f'%(q['shell']['out']['point'][0],q['shell']['in']['point'][0])
            p.text(1133,y,note,15,INK,False,'mm')
            data.append(dict(group=g,target=j,selected=chosen,peak_mm=q['peak'],F=pred[0],R=pred[1],J=sum(pred),
                F_per_duty=pred[0]/.375,R_per_duty=pred[1]/.625,contrast=r['contrast'],note=note))
    p.text(29,962,'*  预先选定的正负扰动方向。正值表示向右的变化，回退窗为正代表该时段少退或多进。',16,MUTE)
    for j,g in enumerate(['cores','contact']):
        rec=forecast['entries'][g][forecast['selection'][g]]
        q=parts(np.array(rec['pos']['x']))
        s,t=[contours('U0',z) for z in (zero(SEEDS['U0']),q)]
        for a,b0 in zip(s,t):
            def xy(v):return (v[:,:2]-[23.1,6.5])*[11,-11]+[326+653*j,1074]
            p.line(xy(a),INK,2.6)
            p.line(xy(a+10*(b0-a)),POS,1.4)
        p.text(326+653*j,1161,labels[g]+'  ·  正向扰动，子午线变化 × 10',15,MUTE,True,'mm')
    p.final().save(OUT/'phase.png')
    csvout('matrix.csv',data)

def evidence():
    data=read(OUT/'gate.json')['tests']
    p=labeled(1320,868,'02    /    可复核性','预测和从静止复算的结果','正向扰动    ·    mm/周期')
    rows=[]
    for i,(key,r) in enumerate(data.items()):
        x=i*649+24
        p.text(x,128,labels[key]+'   /   '+('通过' if r['passed'] else '未通过'),22,TEAL if r['passed'] else POS,True)
        a,b=[np.array(r[k])[0] for k in ('predicted','measured')]
        for j,h in enumerate(['前移窗','回退窗','整周期']):
            y=182+89*j
            p.text(x,y,h,16,INK,True)
            p.line([(x+302,y-23),(x+302,y+38)],MUTE)
            for k,(v,col) in enumerate([(a[j],NEG),(b[j],TEAL)]):
                dy=y-14+30*k
                p.box(x+302+min(0,v*4800),dy,abs(v)*4800,16,col,2)
                p.text(x+578,dy+8,f'{v:+.5f}',16,col,True,'rm')
        legend(p,x+90,432,[(NEG,'梯度预测'),(TEAL,'实际增益')])
        p.text(x,486,'正负响应半差与去掉缩放、相移后的余量',17,INK,True)
        def curve(name):
            v=np.array(r[name])*1000
            return np.r_[v,v[0]]
        y0,y1=curve('wave_odd'),curve('wave_after_fit')
        bound=max(1,np.ceil(max(abs(y0).max(),abs(y1).max())))
        series(p,(x+58,539,510,166),[(y0,INK),(y1,POS)],[-bound,0,bound],unit='μm / 帧')
        legend(p,x+52,758,[(INK,'响应半差'),(POS,'余量')])
        p.text(x+572,758,'余量占 %.1f%%'%(100*r['residual_fraction']),16,INK,True,'rm')
        for sign,h in enumerate(('pos','neg')):
            for j,k in enumerate(('F','R','J','contrast')):
                rows.append(dict(group=key,sign=h,component=k,predicted=r['predicted'][sign][j],
                    measured=r['measured'][sign][j],relative_error=r['relative'][sign][j],
                    odd=r['odd'][j],even=r['even'][j],halfdt_odd_pred=r['half_dt'][j],threshold=r['limit'][j]))
    p.box(0,800,1320,68,BG)
    p.text(26,833,'时段基准取 U0 初形。检验同时覆盖正负方向、9 组分界、时间步减半和整周期响应。详见 probes.csv 与 gate.json。',16,MUTE)
    p.final().save(OUT/'responses.png')
    csvout('probes.csv',rows)

if __name__=='__main__':
    phase_board()
    if (OUT/'gate.json').exists():evidence()
