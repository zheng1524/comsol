"""Real FEM nodal paths on a common time and length scale, including measured contact impulse."""
import json
from pathlib import Path
from functools import lru_cache
from PIL import Image,ImageDraw,ImageFont
import numpy as np
from plots import read,OUT,DATA,TRACK,START,idof,cs,ink,muted,teal,blue,red,VIEWS,dump

def tracks():
    designs = [START,read(DATA/"selected.json"),read(DATA/"reserve.json")]
    return {e:[dict(np.load(TRACK/f"{idof(r)}-{e}-fine.npz")) for r in designs] for e in VIEWS}

def compact(z):
    """Only the phase boundaries are needed for the interactive plot. Preserve all computed frames."""
    t = int(z["t0"])
    kind = np.where(z["magnetic"]<0,5,z["kind"])
    boundaries = {}
    for q,cell in zip(kind,z["cells"]):
        edges = boundaries.setdefault(int(q),set())
        for a,b in zip(cell,np.roll(cell,-1)):
            if (b,a) in edges: edges.remove((b,a))
            else: edges.add((a,b))
    loops = {}
    for q,edges in sorted(boundaries.items()):
        nxt = dict(edges)
        assert len(nxt)==len(edges)
        while nxt:
            i = min(nxt)
            ring = []
            while True:
                ring.append(int(i))
                i = nxt.pop(i)
                if i==ring[0]: break
            loops.setdefault(q,[]).append(ring)
    ids = sorted(set(i for rings in loops.values() for ring in rings for i in ring))
    lut = {i:j for j,i in enumerate(ids)}
    loops = {q:[[lut[i] for i in ring] for ring in rings] for q,rings in loops.items()}
    xy = z["xy_mm"][t:]
    norm = z["impulse_Ns"][t:,:,1]
    dots = []
    for arr,N in zip(xy,norm):
        frac = N/max(N.sum(),1e-15)
        dots.append([[round(float(arr[i,0]),3),round(float(frac[i]),4)] for i in np.flatnonzero(frac>.005)])
    return dict(loops=loops,xy=np.rint(xy[:,ids]*1000).astype(int).reshape(len(xy),-1).tolist(),
            com=z["com_mm"][t:].round(6).tolist(),field=(z["field_T"][t:]*1000).round(5).tolist(),contact=dots)

@lru_cache(None)
def font(n,b=False):
    return ImageFont.truetype("msyhbd.ttc" if b else "msyh.ttc",n)

def movie(e,items):
    frames = []
    width,height = 1130,782
    k = 26
    tags = ["起点  19","方案  A","方案  B"]
    kinds = [np.where(z["magnetic"]<0,5,z["kind"]) for z in items]
    palette = Image.new("P",(1,1))
    from PIL.ImageColor import getrgb
    col = ["#FFFFFF",ink,teal,muted,red,blue,"#EEF4F6","#CCD9DE","#A7BCC7","#FCF9F2","#A6D2E8",*cs,
           *[f"#{n:02x}{n:02x}{n:02x}" for n in range(0,256,5)]]
    palette.putpalette([v for s in col for v in getrgb(s)]+[255]*(768-3*len(col)))
    for j in range(97):
        im = Image.new("RGB",(width,height),"white")
        g = ImageDraw.Draw(im)
        def label(x,y,msg,sz=16,c=ink,b=False):
            g.text((x,y),msg,font=font(sz,b),fill=c,anchor="lm")
        label(30,33,("参考地面    μ = 0.55" if e=="ref" else "低摩擦地面    μ = 0.18")+"    /    同相位质心运动",25,ink,True)
        label(30,69,"1/3 mm 有限元网格    ·    24 帧/周期    ·    黑白圆为质心，蓝点为各节点法向冲量占比",16,muted)
        label(735,36,f"计分   {j/24:4.2f} T     {j*5:3d} ms",18,teal,True)
        B = items[0]["field_T"][j+int(items[0]["t0"])]*1000
        label(734,69,f"磁场   ({B[0]:+.2f}, {B[1]:+.2f})  mT",16,muted)
        g.ellipse((1038,15,1102,79),outline="#CCD9DE",width=2)
        ax,ay = 1070+6.5*B[0],47-6.5*B[1]
        g.line((1070,47,ax,ay),fill=red,width=3)
        g.ellipse((ax-4,ay-4,ax+4,ay+4),fill=red)
        for u,(z,q) in enumerate(zip(items,kinds)):
            bottom = 274+208*u
            x0 = 229
            j0 = int(z["t0"])
            now = j0+j
            xy = z["xy_mm"][now]
            com = z["com_mm"][j0:now+1]
            val = com[-1,0]-com[0,0]
            label(32,bottom-112,tags[u],22,ink,True)
            label(32,bottom-72,f"{val:+.3f}  mm",22,teal,True)
            label(32,bottom-39,"计分起点至当前",15,muted)
            g.rectangle((x0,bottom-172,x0+32*k,bottom),fill="#EEF4F6")
            for tick in range(0,33,4):
                x = x0+k*tick
                g.line((x,bottom-172,x,bottom),fill="#CCD9DE",width=1)
                label(x-5,bottom+15,str(tick),13,muted)
            label(x0+32*k+20,bottom+15,"mm",13,muted)
            g.line((x0,bottom,x0+32*k,bottom),fill=ink,width=2)
            pp = np.rint(xy*[k,-k]+[x0,bottom]).astype(int)
            for poly,t in zip(pp[z["cells"]].reshape(-1,8).tolist(),q):
                g.polygon(poly,fill=cs[t])
            points = [(float(x0+k*x),float(bottom-k*y)) for x,y in com]
            if len(points)>1: g.line(points,fill=ink,width=2)
            xx,yy = points[-1]
            g.ellipse((xx-7,yy-7,xx+7,yy+7),fill="white",outline=ink,width=2)
            g.ellipse((xx-3,yy-3,xx+3,yy+3),fill=ink)
            force = z["impulse_Ns"][now,:,1]
            for ii in np.flatnonzero(force>force.sum()*.005):
                radius = 2+6*np.sqrt(force[ii]/force.sum())
                x = pp[ii,0]
                g.ellipse((x-radius,bottom-radius,x+radius,bottom+radius),fill=blue)
        for x,t,lab in [(33,1,"软材"),(182,2,"磁材 +X"),(354,5,"磁材 −X"),(535,3,"电池"),(677,4,"PCB")]:
            g.rectangle((x,741,x+19,756),fill=cs[t])
            label(x+29,749,lab,16)
        label(869,749,"MAG 003     /     慢放 16 倍",15,muted)
        frames.append(im.quantize(palette=palette,dither=Image.Dither.NONE))
    frames[0].save(OUT/f"motion_{e}.gif",save_all=True,append_images=frames[1:],
          duration=[80]*96+[1200],loop=0,optimize=False,disposal=1)
    frames[33].save(OUT/f"phase_{e}.png")

if __name__=="__main__":
    all_tracks = tracks()
    for env,z in all_tracks.items():
        movie(env,z)
        for one in z:
            compact(one)
