"""Air-only nominal field for bench checks. No robot, fixtures or field data fitted.
Same sphere expression as MAG-017D-stability/repro/sphere.py, MAG-020 HC axes.
Use with Python 3. Optional argument specifies active area height above ABS in mm.
"""
import math,sys,csv
from pathlib import Path
root=Path(__file__).resolve().parents[1]
def field(x,y,z,u,h=79):
    r=(x-50,y,z+h)
    d=math.hypot(*r)
    if d<=25: raise ValueError('Exterior only')
    n=[v/d for v in r]
    s=sum(a*b for a,b in zip(n,u))
    return [1220/3*(25/d)**3*(3*s*a-b) for a,b in zip(n,u)]
def card(z=5.):
    if not (0<=z<=100): raise ValueError('Check height units')
    fp=root/('field-%gmm.csv'%z)
    with fp.open('w',encoding='utf-8-sig',newline='') as f:
        w=csv.writer(f)
        w.writerow(['点位','X_mm','Y_mm','探头敏感点离ABS上表面_mm','球磁矩方向','相位_度','Bx名义_mT','By名义_mT','Bz名义_mT','Bx实测_mT','By实测_mT','Bz实测_mT','已扣背景','备注'])
        for pos,x,y in [('中心',50,0),('后芯投影',21,0),('前芯投影',75,0),('左侧',50,10),('右侧',50,-10)]:
            for i,(d,u) in enumerate([('Z正',(0,0,1)),('X负',(-1,0,0)),('Z负',(0,0,-1)),('X正',(1,0,0))]):
                w.writerow([pos,x,y,z,d,i*90,*[(round(v,3) or 0.0) for v in field(x,y,z,u)],'','','','',''])
if __name__=='__main__':
    card(float(sys.argv[1]) if len(sys.argv)>1 else 5.)
