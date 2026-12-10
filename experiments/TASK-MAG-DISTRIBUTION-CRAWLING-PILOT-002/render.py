"""Rebuild material views and synchronized motion from saved MPM states."""
import argparse
from pathlib import Path
import numpy as np
from PIL import Image, ImageDraw, ImageFont
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
from design import decode,SEED
from preflight import SECOND

COLORS=["#ffffff","#40a49b","#aa3c49","#293e65","#dd9b37"]
TITLES=["Simulated motion on the 0.50 mm grid","Same solid and field, half the time step"]


def figures(folder):
    fig,axes=plt.subplots(2,1,figsize=(6.8,3.6),layout="constrained")
    for ax,p,title in zip(axes,[SEED,SECOND],["Calibration design","Second feasible coarse design"]):
        lab=decode(p)[0]
        ax.imshow(lab,origin="lower",extent=(0,24,0,8),interpolation="nearest",
                  cmap=ListedColormap(COLORS),vmin=0,vmax=4)
        ax.set(title=title,xlabel="Reference x (mm)",ylabel="y (mm)")
    fig.savefig(folder/"materials.png",dpi=130)
    plt.close(fig)
    runs=[np.load(folder/(n+".npz")) for n in ("weak_fine","fine_dt")]
    t0=int(runs[0]["t0"])
    states=[{k:r[k] for k in ("xy_mm","com_mm","field_T","kind","grid_x_mm","support_Ns","time_s")} for r in runs]
    panel_h=153
    frames=[]
    for f in range(t0,len(states[0]["com_mm"])):
        im=Image.new("RGB",(570,2*panel_h+29),"#ffffff")
        pen=ImageDraw.Draw(im)
        for j,s in enumerate(states):
            top=j*panel_h
            floor=top+134
            scale=15
            x0=32
            pen.text((10,top+3),f"{TITLES[j]}  |  phase {((f-t0)%12)/12:.2f}",fill="#172c38")
            pen.text((362,top+19),f"COM shift {s['com_mm'][f,0]-s['com_mm'][t0,0]:+.3f} mm",fill="#172c38")
            bx,by=s["field_T"][f]/0.0045
            pen.line((535,top+57,535+bx*20,top+57-by*20),fill="#2878a3",width=3)
            pen.ellipse((533+bx*20,top+55-by*20,537+bx*20,top+59-by*20),fill="#2878a3")
            pen.line((10,floor,557,floor),fill="#657d87")
            for k,i in zip(s["grid_x_mm"],s["support_Ns"][f]):
                if i>0.01*s["support_Ns"][f].sum():
                    pen.line((x0+k*scale,floor+1,x0+k*scale,floor+6),fill="#d24e12",width=2)
            for (x,y),kind in zip(s["xy_mm"][f],s["kind"]):
                px,py=x0+x*scale,floor-y*scale
                pen.rectangle((px-1,py-1,px+1,py+1),fill=COLORS[kind])
            trail=[(x0+x*scale,floor-y*scale) for x,y in s["com_mm"][t0:f+1]]
            if len(trail)>1:
                pen.line(trail,fill="black",width=2)
            x,y=trail[-1]
            pen.ellipse((x-3,y-3,x+3,y+3),fill="white",outline="black",width=1)
        pen.text((8,2*panel_h+4),"Teal: soft   Red: magnet   Navy: battery   Gold: PCB   Orange: ground impulse   Circle: COM",fill="#172c38")
        frames.append(im.convert("P",palette=Image.Palette.ADAPTIVE,colors=64))
    frames[0].save(folder/"motion.gif",save_all=True,append_images=frames[1:],duration=85,loop=0,optimize=True)
    fail=np.load(folder/"reference.npz")
    frames=[]
    for f,points in enumerate(fail["xy_mm"]):
        im=Image.new("RGB",(585,325),"white")
        pen=ImageDraw.Draw(im)
        pen.text((8,5),"18 mT preflight  |  last saved frame precedes grid exit",fill="#172c38")
        pen.text((8,21),f"t = {fail['time_s'][f]:.2f} s   |   scale bar 5 mm",fill="#172c38")
        pen.line((8,39,58,39),fill="black",width=2)
        pen.line((0,295,585,295),fill="#657d87")
        for (x,y),kind in zip(points,fail["kind"]):
            px,py=290+x*10,295-y*10
            pen.rectangle((px-2,py-2,px+2,py+2),fill=COLORS[kind])
        for x,impulse in zip(fail["grid_x_mm"],fail["support_Ns"][f]):
            if impulse>0.01*fail["support_Ns"][f].sum():
                pen.line((290+x*10,296,290+x*10,301),fill="#d24e12",width=3)
        x,y=fail["com_mm"][f]
        pen.ellipse((287+x*10,292-y*10,293+x*10,298-y*10),fill="white",outline="black")
        frames.append(im.convert("P",palette=Image.Palette.ADAPTIVE,colors=64))
    frames[0].save(folder/"strong_field.gif",save_all=True,append_images=frames[1:],duration=85,loop=0)


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("folder",type=Path)
    figures(parser.parse_args().folder)

