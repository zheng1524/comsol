"""Draw measured kinematics. No synthetic gait, camera tracking or fit to the target."""
from analyze import *
from PIL import Image,ImageDraw,ImageFont
import contourpy
from scipy.spatial import ConvexHull
from functools import lru_cache
FIG=ROOT/'figures';FIG.mkdir(exist_ok=True)
ink='#102d42';teal='#007d72';soft='#cae5e0';coral='#d2472f';ochre='#e58a34';muted='#496072';blue='#295b95'
gold='#fac766';steel='#50728a';paper='#f7faf9';gray='#dae2e5'
@lru_cache(30)
def font(size,bold=False):
    return ImageFont.truetype(os.environ.get('MAG_FONT_BOLD' if bold else 'MAG_FONT','C:/Windows/Fonts/msyh'+('bd' if bold else '')+'.ttc'),size)
def textat(d,xy,txt,size=19,col=ink,bold=False,anchor='lt'):
    d.text(xy,txt,fill=col,font=font(size,bold),anchor=anchor)
def arrow(d,p,q,color=ink,width=3):
    a,b=np.asarray(p),np.asarray(q)
    n=(b-a)/np.linalg.norm(b-a)
    h=np.array([-n[1],n[0]])
    d.line([tuple(a),tuple(b)],fill=color,width=width)
    d.polygon([tuple(b),tuple(b-3.4*width*n+1.6*width*h),tuple(b-3.4*width*n-1.6*width*h)],fill=color)
def lines(a,top=False):
    return contourpy.contour_generator(x=X,y=Z if top else Y,z=a.T).lines(0)
def shape2(f,top=False):
    return f.max(1) if top else f[:,:,len(Z)//2]
def polygon(d,a,color,border=None,w=1):
    if len(a)>2:d.polygon([tuple(q) for q in a],fill=color,outline=border,width=w)

def section(d,tag,org,scale,top=False,other=None):
    fs=fields(tag);z=designs(tag)
    def tr(a):return np.array(org)+a*[scale,-scale]
    colors=[soft,coral,ochre,'#8052a2']
    for j,f in enumerate(fs):
        for a in lines(shape2(f,top),top):
            polygon(d,tr(a),colors[j],teal if not j else None,2)
        if j and not top:
            v=np.argwhere(shape2(f)>0)*H+LO[:2]
            m=v.mean(0);a=np.deg2rad(z['angles'][j-1]);u=np.array([np.cos(a),np.sin(a)])
            arrow(d,tr(m-3*u),tr(m+3*u),ink,max(2,round(scale/3)))
    for i,u in enumerate(z['Q']):
        p=np.array(u)[[0,2 if top else 1]]
        s=np.array([5,5 if top else 1.25] if i==0 else [9,6.5 if top else 2])
        box=[tuple(tr(p+[-s[0],s[1]])),tuple(tr(p+[s[0],-s[1]]))]
        fn=d.ellipse if i==0 and top else d.rectangle
        fn(box,fill=gold if not i else steel,outline=ink,width=1)
        if i:
            if top:d.rectangle([tuple(tr(p+[-3,4])),tuple(tr(p+[3,-4]))],outline='white',width=2)
            else:d.line([tuple(tr(p+[-3,-2])),tuple(tr(p+[3,-2]))],fill='white',width=3)
    if other:
        fs1=fields(other)
        for k,ab in enumerate([(fs[0],fs1[0]),(np.maximum.reduce(fs[1:]),np.maximum.reduce(fs1[1:]))]):
            a,b=[shape2(x,top) for x in ab]
            for y,col in [(np.minimum(a,-b),'#914a98'),(np.minimum(b,-a),'#009a5a')]:
                for u in lines(y,top):polygon(d,tr(u),col)

def board(a,b):
    z=Image.new('RGB',(1580,824),paper);d=ImageDraw.Draw(z)
    textat(d,(43,27),'两条独立谱系的几何与三维仿真结果',33,ink,True)
    textat(d,(43,82),'浅绿色表示胶体轮廓    红 / 橙为磁芯    箭头为参考磁向    黄色为电池    蓝灰为 PCB    白线为窗口',19,muted)
    for j,i in enumerate([a,b]):
        x=43+770*j;r=result3(i,'H');l=result3(i,'L');g=get(i)['geometry']
        textat(d,(x,132),f"{i}    {len(g['cores'])} 芯    {g['spans'][0]:.1f} × {g['spans'][1]:.1f} × {g['spans'][2]:.1f} mm",23,ink,True)
        textat(d,(x,181),'侧剖',16,muted)
        section(d,i,(x+7,323),6.98)
        d.line((x+7,324,x+705,324),fill='#9bb1b6',width=2)
        textat(d,(x,361),'俯视',16,muted)
        section(d,i,(x+7,440),6.98,True)
        d.line((x+7,539,x+77,539),fill=ink,width=3);textat(d,(x+84,530),'10 mm',16)
        ok=r['numeric'] and l['numeric']
        textat(d,(x,581),'名义双地通过' if ok else '双地翻倒，位移仅供失效分析',21,teal if ok else coral,True)
        for k,rec in enumerate([r,l]):
            yy=637+k*68
            textat(d,(x,yy),f"μ = {[.55,.18][k]:.2f}",18,muted)
            textat(d,(x+110,yy),f"{rec['D']:+.3f} mm/周期",20,ink,True)
            textat(d,(x+320,yy),'逐周期  '+'   '.join(f'{u:+.2f}' for u in rec['cycles']),17)
    d.line((798,130,798,738),fill=gray,width=2)
    textat(d,(43,775),'按同一尺度绘制。侧剖为 Z = 0，俯视沿 Y 投影，器件按实际中心投影。位移来自含刚件的全质量质心。',18,muted)
    z.save(FIG/'overview.png')

def atlas():
    info=read(OUT/'diversity.json')
    ids=info['initial_ids']+info['elites'];h=180*((len(ids)+2)//3)
    z=Image.new('RGB',(1530,h+202),paper);d=ImageDraw.Draw(z)
    textat(d,(33,27),f"首批 {len(info['initial_ids'])} 件几何可行构型与当前 {len(info['elites'])} 件档案",30,ink,True)
    textat(d,(33,78),'同一坐标和朝向    每格横向 100 mm    磁向箭头按各芯参考角绘制    几何可行不代表运动有效',18,muted)
    for j,t in enumerate(ids):
        a=get(t);x=30+(j%3)*501;y=126+180*(j//3)
        d.rectangle((x,y,x+478,y+160),fill='white')
        textat(d,(x+13,y+10),t+'   '+str(a['geometry']['count'])+' 芯    '+('初形' if j<len(info['initial_ids']) else '档案'),18,ink,True)
        section(d,t,(x+12,y+135),4.5)
        d.line((x+12,y+136,x+462,y+136),fill=gray,width=2)
    textat(d,(31,h+147),'灰蓝为 PCB，黄色为电池。器件是侧向投影。完整淘汰原因见 rejections.csv。',18,muted)
    z.save(FIG/'atlas.png')

def overlays():
    pairs=read(OUT/'follow.json')
    img=Image.new('RGB',(1620,995),paper);d=ImageDraw.Draw(img)
    textat(d,(35,25),'真实投影与材料变化',32,ink,True)
    textat(d,(35,84),'上两行按相同坐标绘制。第三行与第四行在亲代上标注实体边界差，所有方向等比例。',20,muted)
    for u,row in enumerate(pairs):
        a,b=row['base'],row['child'];x=45+u*790
        textat(d,(x,145),a+'   →   '+b,27,ink,True)
        for j,t in enumerate([a,b,a,a]):
            y=206+174*j
            textat(d,(x,y),['初始侧剖','更新侧剖','侧剖变化','俯视变化'][j],17,muted)
            section(d,t,(x+1,y+101 if j==3 else y+151),7.36,top=j==3,other=b if j>=2 else None)
        d.line((x+1,932,x+74,932),fill=ink,width=3);textat(d,(x+80,924),'10 mm',16)
        textat(d,(x+250,922),'增加',20,'#009a5a',True)
        textat(d,(x+350,922),'移除',20,'#914a98',True)
        textat(d,(x+459,922),'二维均拒绝',20,coral,True)
    img.save(FIG/'changes.png')

def hull(j):
    if j:return grid([[-9,9],[-2,2],[-6.5,6.5]])
    v=np.linspace(0,2*np.pi,24,endpoint=False)
    return np.vstack([np.c_[5*np.cos(v),np.full(24,t),5*np.sin(v)] for t in [-1.25,1.25]])
def outline(tag,name):
    q=trajectory(name);dim=len(q['n'])
    polys=[]
    for j,f in enumerate(fields(tag)):
        for a in lines(shape2(f)):
            mat=matrix(q,np.c_[a,np.zeros(len(a))])
            u=np.stack([(mat@x)[:,:2] for x in q['x']])
            polys.append((j,u))
    r=q['R'];st=q['stats']
    events={}
    for kind,bad in [('翻倒',(r[:,:,4,1] if dim==3 else np.cos(r[:,:,2])).min(1)<=0),
                     ('穿透',st[:,2]>=.25),('黏结错位',st[:,3:5].max(1)>=1),('行列式越界',(st[:,0]<=.5)|(st[:,1]>=1.6))]:
        if bad.any():events.setdefault(int(np.where(bad)[0][0]),kind)
    if len(st)!=321:events[len(st)-1]='积分中断'
    stop=min(events,default=len(st)-1)
    return q,polys,stop,events.get(stop,'')
def film(items,file,caption):
    if (FIG/file).exists():return
    data=[outline(t,n) for t,n in items]
    frames=[];palette=[soft,coral,ochre,'#9575ae']
    # Fixed side-view axes shared by every panel. End at the first detected violation.
    xlo=min(min(u[80:end+1,:,0].min() for _,u in shapes) for _,shapes,end,_ in data)-3
    xhi=max(max(u[80:end+1,:,0].max() for _,u in shapes) for _,shapes,end,_ in data)+3
    ymax=max(max(u[80:end+1,:,1].max() for _,u in shapes) for _,shapes,end,_ in data)+3
    scale=min(564/(xhi-xlo),214/ymax)
    end=max(v[2] for v in data)
    for i in sorted(set(range(80,end+1,3))|{v[2] for v in data}|{160,200,240,280,320} & set(range(end+1))):
        im=Image.new('RGB',(1240,770),paper);d=ImageDraw.Draw(im)
        textat(d,(26,18),caption,25,ink,True)
        textat(d,(837,20),f'{i/40:.3f} T     磁场相位 {i%40*9:03d}°',20,muted)
        theta=2*np.pi*i/40
        arrow(d,(1178,34),np.array([1178,34])+25*np.array([np.cos(theta),-np.sin(theta)]),teal,3)
        for k,((tag,name),(q,shapes,last,reason)) in enumerate(zip(items,data)):
            x=19+(k%2)*610;y=75+(k//2)*318
            j=min(i,last);stop=bool(reason and i>=last)
            d.rectangle((x,y,x+593,y+300),fill='white')
            textat(d,(x+15,y+14),tag+'    μ '+('0.55' if name.endswith('H') else '0.18'),18,ink,True)
            textat(d,(x+573,y+14),f"Δx  {q['cm'][j,0]-q['cm'][80,0]:+.2f} mm",17,blue,False,'rt')
            org=np.array([x+15-xlo*scale,y+260])
            def tr(v):return org+v*[scale,-scale]
            d.line((x+14,y+260,x+577,y+260),fill=muted,width=2)
            for pos in np.arange(np.ceil(xlo/10)*10,xhi,10):
                a1,a2=tr(np.array([pos,0]))
                d.line((a1,a2,a1,a2+7),fill=muted,width=2)
            for h,u in shapes:polygon(d,tr(u[j]),palette[h],teal if h==0 else None,2)
            for h in range(2):
                r=q['R'][j,h];p=hull(h)
                if len(q['n'])==3:xy=(p@r[3:].T+r[0])[:,:2]
                else:
                    c=np.cos(r[2]);s=np.sin(r[2])
                    xy=p[:,:2]@np.array([[c,s],[-s,c]])+r[:2]
                polygon(d,tr(xy[ConvexHull(xy).vertices]),gold if h==0 else steel,ink)
            n=q['pressure'][j];total=n.sum()
            if total>.01*(q['mass'].sum()+1302)*G0:
                for l in np.flatnonzero(n>total*.008):
                    sx=tr(q['x'][j,l,:2])[0]
                    d.line((sx,y+259,sx,y+259-16*(n[l]/n.max())**.5),fill=blue,width=3)
            a1,a2=tr(q['cm'][j,:2]);d.ellipse((a1-5,a2-5,a1+5,a2+5),fill=ink,outline='white',width=2)
            if stop:textat(d,(x+14,y+275),f'{reason}    停于 {last/40:.3f} T',16,coral,True)
        textat(d,(24,725),'固定地面    刻度 10 mm    黑点为质心    蓝线为节点支撑    位移从 2T 起算    触发失效即定格',18,muted)
        frames.append(im.quantize(colors=112,method=Image.Quantize.MEDIANCUT,dither=Image.Dither.NONE))
    frames[0].save(FIG/file,save_all=True,append_images=frames[1:],duration=[90]*(len(frames)-1)+[900],loop=0,optimize=True,disposal=2)
    log(file,len(frames))
def visuals(full=False):
    a,b=read(OUT/'selection.json')['chosen']
    board(a,b);overlays()
    film([(t,label(t,g)) for t in (a,b) for g in 'HL'],'nominal.gif','三维双地复核    同相位侧剖')
    for obj in read(OUT/'follow.json'):
        film([(t,t+'_2'+g) for t in [obj['base'],obj['child']] for g in 'HL'],obj['base']+'.gif','二维更新    上排为亲代，下排为试探件')
    if full:
        atlas()
        for t in [a+'_gradient',a+'_joint']:
            if (OUT/'solid'/(label(t,'L')+'.json')).exists():
                film([(j,label(j,g)) for j in [a,t] for g in 'HL'],t+'.gif','三维更新    上排为亲代，下排为试更件')
if __name__=='__main__':visuals('full' in sys.argv)

