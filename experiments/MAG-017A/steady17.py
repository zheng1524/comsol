"""Six independent conservative design concepts. Only static geometry, no optimizer.
Run from the package folder with the path to the pinned experiments/MAG-016 as input."""
import argparse
import numpy as np
from pathlib import Path
from scipy.optimize import brentq
import seeds17 as sg

# Envelope length, nominal width, battery (X,Y), PCB X,
# (X, center Y, X size, width, target volume) per core.
# 'end' allocates more height under the high-X (+) or low-X (-) end.
# 'arch' allows a small middle relief where the PCB cover permits it.
# 'waist' decreases width near the middle of the initial body.
CASES={
'B01':(78,18.0,(20,6),36,(58,7.7,19,14,1960),(77.5,7,14,12,840), 1.3,.75,.35),
'B02':(76,18.5,(43,6),26,(58,7.4,15,13,1500),(76,7.3,16,13,1300),.6,.35,.7),
'B03':(78,17.2,(56,5.8),40,(21.5,7.3,14,14,1400),(73,7.4,17,14,1400),0.,1.5,1.4),
'B04':(62,20.2,(50,10.1),50,(29,7.7,15,14,1260),(71,7.8,15,14,1540),0.,0.,0.),
'B05':(76,17.5,(40,6.1),74,(24,7.5,17,14,1620),(55,7.5,14,13,1180),-.75,.9,.55),
'B06':(73,18.7,(79,6.2),63,(26,7.3,15,13,1050),(43.5,7.6,16,14,1750),-1.,.30,1.5)
}
def compose(name):
    g,x,y,z=sg.g,sg.x,sg.y,sg.z
    L,W,bat,pcb,c1,c2,end,arch,waist=CASES[name]
    d=dict(Q=[[*bat,0.],[pcb,5.,0.]],tilt_deg=[0.,0.],angles=[44.19795631765649,-152.41499105482006],
           seed=17100+int(name[1:]),parent='independent_'+name,symmetric=True)
    def fillet(dx,dy,dz,r):
        # Positive inside a box with rounded edges.
        a,b,c=dx+r,dy+r,dz+r
        return r-(np.sqrt(np.maximum(a,0)**2+np.maximum(b,0)**2+np.maximum(c,0)**2)
                  +np.minimum(np.maximum(np.maximum(a,b),c),0))
    def core(info):
        cx,cy,l,w,goal=info
        def f(h):return fillet(abs(x-cx)-l/2,abs(y-cy)-h/2,abs(z)-w/2,1.7)
        return f(brentq(lambda h:g.volume(f(h))-goal,3.5,11,xtol=1e-9))
    u,v=core(c1),core(c2)
    b,p=[q.reshape(g.SH) for q in g.rigid(g.XYZ,d)]
    pad=g.box_sdf(g.XYZ-d['Q'][1],[9.8,2,7.2]).reshape(g.SH)
    need=np.maximum.reduce([1.60-b,1.62-p,1.5-pad,1.65+u,1.65+v])
    t=np.clip((x-50)/(L/2),-1,1)
    low=1.5+arch*np.maximum(1-(t/.69)**2,0)**2
    wid=W/2-waist*(1-t*t)
    def surf(h):
        top=h+end*t
        raw=fillet(abs(x-50)-L/2,np.maximum(low-y,y-top),abs(z)-wid,2.7)
        return g.demould(np.minimum(sg.cap,sg.fuse(raw,need,2.3)))
    a=sg.level(surf,g.TARGETS[0],6.,19.)
    A=np.round(np.stack([a,u,v]).clip(-8.,8.),6)
    geo=g.inspect(d,A)
    if not geo['ok']:raise ValueError((name,geo['reason'],geo.get('min_gap')))
    assert np.array_equal(A,A[:,:,:,::-1])
    return d,A,geo
if __name__=='__main__':
    par=argparse.ArgumentParser()
    par.add_argument('mag016')
    par.add_argument('--out',default='steady_replay')
    opt=par.parse_args()
    tmp=sg.attach(opt.mag016)
    for name in CASES:
        d,a,m=compose(name)
        sg.store(name,d,a,m,Path(opt.out))
        print(name,'L/H/W',np.round(m['spans'],2),'min gap',round(m['min_gap'],3),'cores',np.round(m['cores'],3),flush=True)
