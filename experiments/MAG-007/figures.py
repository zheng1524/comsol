"""Same scales for all designs and for all four synchronized views."""
import numpy as np
from PIL import Image
from graphics import (FIG,Canvas,F,INK,SLATE,TEAL,WHITE,BG,PLUS,MINUS,
                      AMBER,GEL,LINE,BAY,ref_shapes,frame,record,inspect)
from geometry import read, OUT, decode, C, save, baseline, birth

def configurations():
    locked = read(OUT/"locked.json")
    return {"U0":birth()[1],**{d:decode(t["z"]) for d,t in locked.items()}}

def arrow(c,x,y,dirn,width):
    tip = x+dirn*width*.5
    c.line([(x-dirn*width*.5,y),(tip,y)],WHITE,2.3)
    c.polygon([(tip+dirn*3,y),(tip-dirn*6,y-5),(tip-dirn*6,y+5)],WHITE)

def plans():
    c = Canvas(1680,870)
    c.text(32,35,"内嵌电子舱与双磁芯",30,INK,True)
    c.text(423,38,"同尺度  /  mm     ·     软体 6,084 mm³     ·     负载 1,521 mm³     ·     整机 9.726 g",18,SLATE)
    for j,(name,g) in enumerate(configurations().items()):
        l = 20+550*j
        c.box(l,88,538,718,WHITE,12)
        title = ["U0    共同起点","H    高摩擦面优选","L    低摩擦面优选"][j]
        c.text(l+20,119,title,22,INK,True)
        x,y,z = g["spans"]
        c.text(l+20,154,f"长 × 宽 × 高     {x:.2f} × {z:.2f} × {y:.2f}",17,SLATE)
        scale = 9.75
        x0 = l+28
        bx,by = g["bay"]
        for top,cy in [(False,346),(True,495)]:
            c.text(l+20,192 if not top else 392,"中央侧剖   XY" if not top else "俯视透视   XZ",14,SLATE,True)
            pt = lambda a: np.asarray(a)*[scale,-scale]+[x0,cy]
            shell,p,m,case = ref_shapes(g,top)
            c.polygon(pt(shell),GEL,TEAL,1.6)
            for core,col,dirn in [(p,PLUS,1),(m,MINUS,-1)]:
                c.polygon(pt(core),col)
                xy = pt(core.mean(0))
                arrow(c,*xy,dirn,.53*np.ptp(core[:,0])*scale)
            c.polygon(pt(case),BAY,INK,1.4)
            if not top:
                a,b = bx+6,bx+12
                ya,yb = np.interp([a,b],g["arms"][1][:,0],g["arms"][1][:,1])
                c.polygon(pt([[a,by],[b,by],[b,yb],[a,ya]]),WHITE,TEAL,1)
                c.line(pt([[a,by],[b,by]]),"#FFB947",3)
                c.text(*pt([bx+9,by+3.25]),"18 × 6.5",16,WHITE,True,"mm")
            else:
                c.text(*pt([bx+9,0]),"18 × 13",16,WHITE,True,"mm")
            c.line([(x0,cy+15 if not top else cy+89),(x0+x*scale,cy+15 if not top else cy+89)],LINE)
        c.text(l+21,614,f"舱左下角   ({bx:.2f}, {by-g['floor']:.2f})",16,SLATE,True)
        for k,col in enumerate([PLUS,MINUS]):
            s = ["+X","−X"][k]
            xx,yy = g["cmag"][k]-[0,g["floor"]]
            c.text(l+21,650+34*k,f"{s}    {g['volumes'][k]:.1f} mm³       芯心 ({xx:.2f}, {yy:.2f})",16,col,True)
        co = g["coat"]
        c.line([(l+21,710),(l+517,710)])
        c.text(l+21,738,"舱周覆胶       顶           侧          窗外底面",16,SLATE)
        c.text(l+21,771,f"最小厚度       {co['top']:.2f}         {co['side']:.2f}          {co['bottom']:.2f}  mm",16,INK,True)
    for i,(t,col) in enumerate([("PVA 水凝胶",GEL),("正向芯",PLUS),("负向芯",MINUS),("刚性封装",BAY),("感应窗底膜 0.25 mm",AMBER)]):
        loc = [40,254,442,620,834][i]
        c.box(loc,831,23,14,col,2)
        c.text(loc+32,837,t,16,SLATE)
    c.text(1643,837,"芯宽 10 mm    ·    原点为左端与最低点",16,SLATE,anchor="rm")
    c.result().save(FIG/"geometry.png")

def four():
    q = read(OUT/"locked.json")
    return ["U0_H",q["H"]["tag"],"U0_L",q["L"]["tag"]]

def render(i,tags):
    c = Canvas(1120,626)
    c.box(0,0,1120,62,INK)
    c.text(22,30,"双芯磁驱  /  同步实算",21,WHITE,True)
    c.text(545,31,f"t = {i/F*C['T_s']:.3f} s      {i/F:.2f} T",18,WHITE,True,"mm")
    c.text(1097,30,"地面固定    ·    Δx 相对 4T    ·    mm",15,WHITE,anchor="rm")
    for j,tag in enumerate(tags):
        r,d,_ = record(tag)
        l,t = 15+(j%2)*551,76+247*(j//2)
        c.box(l,t,539,235,WHITE,10)
        c.text(l+16,t+23,f"{r['env']}  μ {r['mu']:.2f}    /    "+("U0" if j%2==0 else "优选  "+tag),17,INK,True)
        dx = frame(c,tag,i,l+41,t+204,8.94,478)
        c.text(l+516,t+23,f"Δx  {dx:+.3f}",18,TEAL if dx>=0 else PLUS,True,"rm")
    c.dot(38,592,6,WHITE)
    c.dot(38,592,4,INK)
    c.text(50,592,"整机质心",15,SLATE)
    c.box(178,587,18,10,AMBER,4)
    c.text(207,592,"接触区（法向冲量）",15,SLATE)
    c.text(489,592,"左侧  U0      右侧  本面优选",15,SLATE)
    c.text(1095,592,"4T – 8T   /   真实形变比例",15,SLATE,anchor="rm")
    return c.result()

def movie():
    tags = four()
    frames = []
    for k,i in enumerate(range(4*F,8*F+1,2)):
        im = render(i,tags)
        if i in (7*F,7*F+F//4,7*F+F//2,7*F+3*F//4):
            im.save(FIG/f"frame{k:02}.png")
        if not k:
            palette = im.quantize(96,method=Image.Quantize.MEDIANCUT)
        frames.append(im.quantize(palette=palette,dither=Image.Dither.NONE))
    frames[0].save(FIG/"motion.gif",save_all=True,append_images=frames[1:],duration=80,
                   loop=0,disposal=1,optimize=True)
    # A compact contact sheet of the last cycle. Rows use identical observation times.
    c = Canvas(1420,664)
    c.text(28,30,"末周期    /    同相位关键帧",22,INK,True)
    c.text(1386,31,"Δx 相对 4T    ·    地面固定    ·    mm",15,SLATE,anchor="rm")
    for k in range(4):
        i = 7*F+k*F//4
        x = 144+316*k
        c.text(x+140,78,f"{i/F:.2f} T     ·     {i/F*.12:.3f} s",16,SLATE,True,"mm")
        for j,tag in enumerate(tags):
            y = 208+j*140
            c.box(x-20,y-111,309,136,WHITE,7)
            if k==0:
                c.text(17,y-44,["H  ·  U0","H  ·  优选","L  ·  U0","L  ·  优选"][j],16,INK,True)
            dx = frame(c,tag,i,x,y,5.13,276,True)
            d = record(tag)[1]
            f = d["support"][i]
            c.text(x+130,y+13,f"Δx {dx:+.3f}      舱下承重 {f[1]/max(f.sum(),1e-9):.0%}",12,SLATE,anchor="mm")
    c.result().save(FIG/"keyframes.png")

if __name__=="__main__":
    plans()
    movie()
    for k in range(1,13):
        inspect(k)
