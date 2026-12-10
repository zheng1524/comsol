"""Compare baseline and selected motion on identical axes, at the same field phase."""
import argparse
import json
from pathlib import Path
import numpy as np
from PIL import Image,ImageDraw
from render import COLORS
from finalists import best_rows


def select(folder,env):
    winners=best_rows(folder/"search")
    best=max((r for r in winners.values() if r["env"]==env),key=lambda r:r["mean_mm"])
    key=env+"-"+best["strategy"]+"-"+str(best["seed"])
    manifest=json.loads((folder/"review/manifest.json").read_text())
    data={}
    if env=="ref" and manifest[key]["ref"]==manifest["baseline"]["ref"] and "ref_distinct" in manifest:
        key="ref_distinct"
    for j,selected in enumerate(("baseline",key)):
        tag=manifest[selected][env]
        s=np.load(folder/"review"/(tag+".npz"))
        # Four interior material points per reference cell, from the stored 6x6 rule.
        local=np.arange(len(s["kind"]))%36
        ids=np.flatnonzero(np.isin(local,[7,10,25,28]))
        t=int(s["t0"])
        for name in ("com_mm","field_T","support_Ns","time_s"):
            data[f"{name}{j}"]=s[name][t:]
        data[f"x{j}"]=s["xy_mm"][t:,ids]
        data[f"labels{j}"]=s["kind"][ids]
        data[f"grid{j}"]=s["grid_x_mm"]
        data[f"name{j}"]=selected
    np.savez_compressed(folder/f"gait_{env}_samples.npz",**data)


def draw(folder,env):
    s=np.load(folder/f"gait_{env}_samples.npz")
    xs=np.concatenate([s[f"x{j}"][:,:,0].ravel() for j in (0,1)])
    ys=np.concatenate([s[f"x{j}"][:,:,1].ravel() for j in (0,1)])
    scale=11
    if scale*(np.ptp(xs)+2)>535 or scale*(ys.max()+1)>103:
        raise ValueError("shared physical scale requires a larger viewport")
    xoff=18-scale*xs.min()
    frames=[]
    for f in range(len(s["com_mm0"])):
        im=Image.new("RGB",(575,370),"white")
        pen=ImageDraw.Draw(im)
        for j in (0,1):
            t=158*j
            ground=t+142
            com=s[f"com_mm{j}"]
            bx,by=s[f"field_T{j}"][f]/0.0045
            pen.text((9,t+4),f"{env}: {str(s['name'+str(j)])}   |   COM shift {com[f,0]-com[0,0]:+.3f} mm   |   cycle {f/12:.2f}",fill="#172c38")
            for pt,k in zip(s[f"x{j}"][f],s[f"labels{j}"]):
                x=xoff+scale*pt[0]
                y=ground-scale*pt[1]
                pen.rectangle((x-2,y-2,x+2,y+2),fill=COLORS[k])
            trail=[(xoff+scale*x,ground-scale*y) for x,y in com[:f+1]]
            if len(trail)>1:
                pen.line(trail,fill="black",width=2)
            x,y=trail[-1]
            pen.ellipse((x-3,y-3,x+3,y+3),fill="white",outline="black")
            pen.line((8,ground,567,ground),fill="#657d87")
            reaction=s[f"support_Ns{j}"][f]
            for x,imp in zip(s[f"grid{j}"],reaction):
                if imp>0.01*reaction.sum():
                    pen.line((xoff+scale*x,ground+1,xoff+scale*x,ground+5),fill="#d24e12",width=2)
            px,py=526+bx*18,t+42-by*18
            pen.line((526,t+42,px,py),fill="#2878a3",width=2)
            pen.ellipse((px-2,py-2,px+2,py+2),fill="#2878a3")
        pen.text((8,320),"Teal: soft   Red: magnet   Navy: battery   Gold: PCB   Orange: floor impulse",fill="#172c38")
        pen.text((8,341),"Circle and line: mass center and its trajectory   |   5 mm",fill="#172c38")
        pen.line((323,348,323+5*scale,348),fill="#222",width=2)
        frames.append(im.convert("P",palette=Image.Palette.ADAPTIVE,colors=64))
    frames[0].save(folder/f"gait_{env}.gif",save_all=True,append_images=frames[1:],duration=85,loop=0,optimize=True)


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("folder",type=Path)
    parser.add_argument("--extract",action="store_true")
    args=parser.parse_args()
    for env in ("ref","low"):
        if args.extract:
            select(args.folder,env)
        draw(args.folder,env)
