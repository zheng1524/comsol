"""Figures and animation from recorded nodal motion. The camera never follows the CM."""
import os, functools
from pathlib import Path
from PIL import Image, ImageDraw, ImageFont
import numpy as np
from tracks import load
from geometry import C, ROOT, OUT, decode, baseline, read, outline

FIG = OUT/"figures"
FIG.mkdir(exist_ok=True,parents=True)
INK,SLATE,LINE = "#102B40","#465F73","#C7D6DF"
BG,WHITE,GEL,TEAL = "#F1F6F9","#FFFFFF","#AFE1DC","#17766E"
PLUS,MINUS,BAY,AMBER = "#D54D37","#475DB1","#36556D","#F69822"
F = C["frames_per_T"]
A = 2

@functools.lru_cache(None)
def font(size,bold):
    path = os.getenv("MAG007_BOLD" if bold else "MAG007_FONT",
                     "C:/Windows/Fonts/msyh"+("bd" if bold else "")+".ttc")
    return ImageFont.truetype(path,round(A*size))

class Canvas:
    def __init__(self,w,h):
        self.im = Image.new("RGB",(A*w,A*h),BG)
        self.d = ImageDraw.Draw(self.im)
    def text(self,x,y,msg,size=14,col=INK,bold=False,anchor="lm"):
        self.d.text((round(A*x),round(A*y)),str(msg),fill=col,font=font(size,bold),anchor=anchor)
    def line(self,pts,col=LINE,w=1):
        self.d.line([tuple(a) for a in np.rint(A*np.asarray(pts)).astype(int).tolist()],
                    fill=col,width=round(A*w),joint="curve")
    def polygon(self,pts,col,stroke=None,w=1):
        p = np.asarray(pts)
        self.d.polygon([tuple(a) for a in np.rint(A*p).astype(int).tolist()],fill=col)
        if stroke:
            self.line(np.vstack([p,p[0]]),stroke,w)
    def box(self,x,y,w,h,col=WHITE,r=0):
        self.d.rounded_rectangle([x*A,y*A,(x+w)*A,(y+h)*A],r*A,fill=col)
    def dot(self,x,y,r,c):
        self.d.ellipse(((x-r)*A,(y-r)*A,(x+r)*A,(y+r)*A),fill=c)
    def result(self):
        return self.im.resize((self.im.width//A,self.im.height//A),Image.Resampling.LANCZOS)

def mapped(points,ref,tri):
    v = ref[tri]
    inv = np.linalg.inv(v[:,1:]-v[:,:1])
    uv = np.einsum("pti,tij->ptj",points[:,None,:]-v[None,:,0],inv)
    bary = np.concatenate([1-uv.sum(2,keepdims=True),uv],2)
    row = np.arange(len(points))
    k = np.argmax(bary.min(2),axis=1)
    assert bary[row,k].min()>-1e-4
    return tri[k],bary[row,k]

@functools.lru_cache(maxsize=10)
def record(tag):
    r = read(OUT/"runs"/(tag+".json"))
    g = baseline() if r["z"] is None else decode(r["z"])
    d = load(tag)
    if g["coat"]:
        x,y = g["bay"]
        ring = d["ring"]
        u = d["x0"][ring]
        d["slot"] = ring[(abs(u[:,0]-x-9)<=3.00001)&(u[:,1]<y-g["floor"])]
    core = []
    for p in g["cores"]:
        pts = np.vstack([np.linspace(u,v,24,endpoint=False) for u,v in zip(p,np.roll(p,-1,0))])
        core.append(mapped(pts-[0,g["floor"]],d["xy"][0].astype(float),np.vstack([d["tri"][::4],d["tri"][1::4]])))
    return r,d,core

def frame(c,tag,i,x0,y0,s,w,small=False):
    r,d,cores = record(tag)
    X = d["xy"][i]
    pt = lambda p: np.asarray(p)*[s,-s]+[x0,y0]
    c.line([(x0-1.4*s,y0),(x0+w,y0)],SLATE,1.2)
    for tick in range(0,51,5):
        px = x0+tick*s
        c.line([(px,y0),(px,y0+4)],SLATE)
        if not small and tick%10==0:
            c.text(px,y0+13,tick,10,SLATE,anchor="mm")
    c.polygon(pt(X[d["ring"]]),GEL,TEAL,1.1)
    for (t,b),color in zip(cores,[PLUS,MINUS]):
        c.polygon(pt(np.einsum("nki,nk->ni",X[t],b)),color)
    window = np.array([(2*X[-4]+X[-3])/3,(X[-4]+2*X[-3])/3])
    if "slot" in d:
        c.polygon(pt(np.vstack((X[d["slot"]],window[::-1]))),WHITE,TEAL,.8)
    c.polygon(pt(X[-4:]),BAY,INK)
    c.line(pt(window),"#F3CF74",max(1,s*.25))
    if not small:
        c.text(*pt(X[-4:].mean(0)+[0,1.72]),"TTP223  +  LIR1025",10,WHITE,True,"mm")
    px,py = pt(d["cm"][i])
    c.dot(px,py,4.5 if not small else 3.4,WHITE)
    c.dot(px,py,2.8 if not small else 2,INK)
    norm = d["jn"][i]
    for j in np.flatnonzero(norm>0):
        x,y = pt(X[j])
        radius = 1.1+(3.6 if not small else 2.5)*np.sqrt(norm[j]/norm.sum())
        c.line([(x-radius,y0),(x+radius,y0)],AMBER,2*radius)
    return d["cm"][i,0]-d["cm"][min(len(d["cm"])-1,4*F),0]

def ref_shapes(g,top=False):
    outlines = []
    blocks = [np.vstack((g["arms"][0],g["arms"][2]))] if g["coat"] else g["arms"]
    for a in blocks:
        outlines.append(outline(a) if not top else np.vstack([a[:,[0,3]]*[1,-.5],a[::-1,[0,3]]*[1,.5]]))
    for p in g["cores"]:
        h = g["core_width"]/2
        outlines.append(p if not top else np.c_[p[:,0],[-h,-h,h,h]])
    x,y = g["bay"]
    y,h = (-6.5,13) if top else (y,6.5)
    outlines.append(np.array([[x,y],[x+18,y],[x+18,y+h],[x,y+h]]))
    return outlines

def overlay(c,old,new,x,y,s,top=False):
    for g,col,w in [(old,"#EC875C",2.6),(new,"#126D77",1.15)]:
        for p in ref_shapes(g,top):
            c.line(np.vstack([p,p[0]])*[s,-s]+[x,y],col,w)

def inspect(k):
    c = Canvas(1380,1082)
    c.text(26,32,f"第 {k:02} 轮    /    中心轮廓与提案实算帧",23,INK,True)
    c.text(526,33,"更新前",15,"#CE6139",True)
    c.text(605,33,"更新后",15,TEAL,True)
    c.text(1350,32,"地面固定   ·   橙色为法向冲量   ·   各列同相位   ·   mm",15,SLATE,anchor="rm")
    for j,e in enumerate("HL"):
        p = read(OUT/"rounds"/f"{e}{k:02}.json")
        before,after = decode(p["z"]),decode(p["after"])
        y = 62+508*j
        c.box(18,y,1344,491,WHITE,10)
        c.text(38,y+24,f"{e}    μ = {C['mu'][e]}     {p['method']}     本轮后实算最佳  {p['winner']}",17,INK,True)
        overlay(c,before,after,54,y+206,10.1)
        overlay(c,before,after,746,y+122,10.1,True)
        u = p["change"]
        c.text(38,y+224,"芯心 Δ(x,y)   "+"    ".join(f"({x:+.3f}, {v:+.3f})" for x,v in u["dcore"])+
               f"     正芯 ΔV {u['dv'][0]:+.3f} mm³     腹面最大 |Δy| {u['belly_max']:.3f}     舱 Δ(x,y) ({u['dbay'][0]:+.3f}, {u['dbay'][1]:+.3f})",14,SLATE)
        for t in range(4):
            c.text(326+286*t,y+250,f"{7+t*.25:.2f} T",14,SLATE,True,"mm")
        for row,tag in enumerate(p["tags"]):
            r = read(OUT/"runs"/(tag+".json"))
            u = y+349+111*row
            c.text(39,u-56,tag+"   "+("+" if row==0 else "−"),16,INK,True)
            if r["status"]:
                c.text(38,u-26,r["status"][0],13,PLUS)
                continue
            c.text(39,u-31,f"S   {r['S']:+.4f}",15,TEAL,True)
            c.text(39,u-7,f"回滑  {r['back']:.4f}",13,SLATE)
            for t in range(4):
                i = 7*F+t*F//4
                x = 202+286*t
                dx = frame(c,tag,i,x,u,4.85,255,True)
                d = record(tag)[1]
                c.text(x,u+15,f"Δx {dx:+.3f}    弯 {d['bend'][i]:+.2f}    舱下承重 {d['support'][i,1]/max(1.e-10,d['support'][i].sum()):.0%}",11,SLATE)
    c.result().save(FIG/f"round{k:02}.png")

if __name__=="__main__":
    import sys
    for k in sys.argv[1:]:
        inspect(int(k))
