"""Draw measured kinematics. No synthetic gait, camera tracking or fit to the target."""
from trial import *
from design import fields as real_fields
from archive import OLD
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

@lru_cache(9)
def stored(tag):
    if not tag.startswith('old_'):return real_fields(tag)
    key=tag[4:]
    if key==BASE[0]:return real_fields(key)
    d=read(OLD/'plans'/(key+'.json'))['design']
    f=decode(d)[0]
    k=d['local_step']
    b=make_basis(f,d['Q'][1],k['selected'])
    t=apply(b,k['q'],k['repair'])[0]
    g=inspect(t,d['Q']);assert g['ok']
    np.testing.assert_allclose(g['cores'],read(OLD/'plans'/(key+'.json'))['geometry']['cores'],atol=1e-7)
    return d,t
def fields(tag):return stored(tag)[1]
def designs(tag):return stored(tag)[0]
def short(tag):
    return {'old_3163_019':'019  初始构型','old_3163_019_joint':'019  联合扰动','old_3163_019_gradient':'019  梯度试更'}.get(tag,tag.replace('3163_','').replace('_',' · '))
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

def hull(j):
    if j:return grid([[-9,9],[-2,2],[-6.5,6.5]])
    v=np.linspace(0,2*np.pi,24,endpoint=False)
    return np.vstack([np.c_[5*np.cos(v),np.full(24,t),5*np.sin(v)] for t in [-1.25,1.25]])
def outline(tag,name):
    if tag.startswith('old_'):
        q=load(OLD/'tracks'/(name+'.npz'));q['x']=q['x0']+.001*q['u']
    else:q=trajectory(name)
    dim=len(q['n'])
    polys=[]
    for j,f in enumerate(fields(tag)):
        for a in lines(shape2(f)):
            mat=transfer(q["n"],q["ids"],np.c_[a,np.zeros(len(a))])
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
def film(items,file,caption,refresh=False):
    if (FIG/file).exists() and not refresh:return
    height=135+318*((len(items)+1)//2)
    data=[outline(t,n) for t,n in items]
    side_reject={t for t,n in items if not t.startswith('old_') and 'side' in result(t)['issues']}
    frames=[];palette=[soft,coral,ochre,'#9575ae']
    # Fixed side-view axes shared by every panel. End at the first detected violation.
    xlo=min(min(u[160:end+1,:,0].min() for _,u in shapes) for _,shapes,end,_ in data)-3
    xhi=max(max(u[160:end+1,:,0].max() for _,u in shapes) for _,shapes,end,_ in data)+3
    ymax=max(max(u[160:end+1,:,1].max() for _,u in shapes) for _,shapes,end,_ in data)+3
    scale=min(564/(xhi-xlo),214/ymax)
    end=max(v[2] for v in data)
    for i in sorted(set(range(160,end+1,2))|{v[2] for v in data}|{160,200,240,280,320} & set(range(end+1))):
        im=Image.new('RGB',(1240,height),paper);d=ImageDraw.Draw(im)
        textat(d,(26,18),caption,25,ink,True)
        textat(d,(837,20),f'{i/40:.3f} T     磁场相位 {i%40*9:03d}°',20,muted)
        theta=2*np.pi*i/40
        arrow(d,(1178,34),np.array([1178,34])+25*np.array([np.cos(theta),-np.sin(theta)]),teal,3)
        for k,((tag,name),(q,shapes,last,reason)) in enumerate(zip(items,data)):
            x=19+(k%2)*610;y=75+(k//2)*318
            j=min(i,last);stop=bool(reason and i>=last)
            d.rectangle((x,y,x+593,y+300),fill='white')
            textat(d,(x+15,y+14),short(tag)+'    μ '+('0.55' if name.endswith('H') else '0.18' if name.endswith('L') else '0.52'),18,ink,True)
            textat(d,(x+573,y+14),f"Δx  {q['cm'][j,0]-q['cm'][160,0]:+.2f} mm",17,blue,False,'rt')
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
            if tag in side_reject:
                textat(d,(x+15,y+45),'全窗验收未通过    /    持续侧滑',16,coral,True)
            if stop:textat(d,(x+14,y+275),f'{reason}    停于 {last/40:.3f} T',16,coral,True)
        if len(items)%2:
            x=629;y=75+(len(items)//2)*318
            d.rectangle((x,y,x+593,y+300),fill='white')
            textat(d,(x+19,y+17),'同帧读数    /    自 4T 起',20,teal,True)
            textat(d,(x+19,y+61),'构型',16,muted)
            for off,label in [(279,'ΔX mm'),(378,'ΔZ mm'),(478,'最大倾角 °'),(573,'N / Mg')]:
                textat(d,(x+off,y+61),label,15,muted,False,'rt')
            for idx,((tag,name),(q,_,last,_)) in enumerate(zip(items,data)):
                j=min(i,last);dy=y+97+idx*36
                dx,_,dz=q['cm'][j]-q['cm'][160]
                roll0=abs(q['roll'][j]).max()
                textat(d,(x+19,dy),short(tag),16,ink,True)
                for off,v in zip([279,378,478,573],['%+.3f'%dx,'%+.3f'%dz,'%.2f'%roll0,'%.3f'%q['ratio'][j] if j<320 else '—']):
                    textat(d,(x+off,dy),v,16,blue,False,'rt')
        textat(d,(24,height-44),'固定地面    刻度 10 mm    黑点为质心    蓝线为节点支撑    位移从 4T 起算    触发失效即定格',18,muted)
        if side_reject:
            d.rectangle((0,height-55,1240,height-1),fill=paper)
            textat(d,(24,height-44),'固定地面    每格 10 mm    黑点为质心    蓝线为节点支撑    位移从 4T 起算    侧滑拒绝件保留完整轨迹',18,muted)
        frames.append(im.quantize(colors=112,method=Image.Quantize.MEDIANCUT,dither=Image.Dither.NONE))
    frames[0].save(LOC/file,save_all=True,append_images=frames[1:],duration=[90]*(len(frames)-1)+[900],loop=0,optimize=True,disposal=2)
    (LOC/file).replace(FIG/file)
    log(file,len(frames))
def legacy():
    tags=['old_3163_019'+s for s in ('','_joint','_gradient')]
    img=Image.new('RGB',(1580,1110),paper);d=ImageDraw.Draw(img)
    textat(d,(40,25),'3163_019   /   原始双芯、联合扰动与梯度试更',34,ink,True)
    textat(d,(42,84),'MAG-012  ·  同尺度侧剖与俯视投影       红橙为两枚磁芯，箭头为充磁方向，黄为电池，蓝灰为 PCB，白为窗口',20,muted)
    for i,tag in enumerate(tags):
        y=135+i*305
        shortname=tag[4:]
        a,b=[read(OLD/'solid'/(shortname+'_3'+g+'.json')) for g in 'HL']
        d.rectangle((30,y,1550,y+288),fill='white')
        textat(d,(55,y+18),short(tag),25,teal if i!=2 else coral,True)
        textat(d,(384,y+21),'H   %.4f     /     L   %.4f    mm/周期'%(a['D'],b['D']),20,ink,True)
        textat(d,(1050,y+21),'旧验收    H 通过     L '+('通过' if b['usable'] else '周期波动，未通过'),19,muted)
        section(d,tag,(54,y+246),7.1)
        section(d,tag,(812,y+165),7.1,top=True)
        d.line((55,y+247,765,y+247),fill=gray,width=2)
        if i:
            rec=read(OLD/'plans'/(shortname+'.json'))
            textat(d,(57,y+258),'旧口径表面 RMS  %.4f mm'%rec['rms'],16,muted)
    d.line((48,1074,119,1074),fill=ink,width=3)
    textat(d,(132,1063),'10 mm      左图 Z = 0，右图沿 Y 投影。实际改形很小，未放大。两种试更均从同一亲代出发。',18,muted)
    img.save(FIG/'archive019.png')
    film([(t,t[4:]+'_3'+g) for t in tags for g in 'HL'],'archive019.gif','3163_019    旧 H / L 双地同步回放   ·   三维轨迹侧剖')
if __name__=='__main__' and 'old' in sys.argv:legacy()
