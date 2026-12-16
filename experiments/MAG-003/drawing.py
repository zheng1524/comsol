"""Vector A4 manufacturing sheets. Coordinates in millimetres, embedded font."""
from pathlib import Path
import json
import os,sys
import numpy as np
from reportlab.lib.colors import HexColor
from reportlab.lib.units import mm
from reportlab.pdfgen.canvas import Canvas
from reportlab.pdfbase import pdfmetrics as fm
from reportlab.pdfbase.ttfonts import TTFont
from pypdf import PdfReader

root = Path(__file__).resolve().parent
out = root/"output"
reserve = "--reserve" in sys.argv
directory = out/("reserve" if reserve else "print")
dest = out/"pdf"
dest.mkdir(exist_ok=True)
fontdir = Path(os.environ.get("WINDIR","C:/Windows"))/"Fonts"
for name,file in [("cn","msyh.ttc"),("bold","msyhbd.ttc")]:
    fm.registerFont(TTFont(name,str(fontdir/file),subfontIndex=0))
ink,teal,gray,light,white = "#142F43","#007568","#496478","#D7E3E8","#FFFFFF"
colors = [white,"#79CFC0","#D34750","#354B72","#8055A5","#F5AA4B"]
rec = json.loads((directory/"reference.json").read_text())
digest = rec["design_sha"][:16]
a = np.array(rec["labels"])
types = np.where((a==2)&(np.indices(a.shape)[1]>=12),5,a)
manifest = json.loads((directory/digest/"manifest.json").read_text())
test = json.loads((directory/"tooling_check.json").read_text())
assert test["digest"]==rec["design_sha"] and manifest["inputs"]["design_sha"]==rec["design_sha"]
holes = rec["module_origins"]
pdf = dest/("MAG003_B_A4.pdf" if reserve else "MAG003_A_A4.pdf")
c = Canvas(str(pdf),pagesize=(297*mm,210*mm),pageCompression=1)
c.setTitle("MAG-003   带载磁驱软体 / 名义尺寸与工装")
c.setAuthor("MAG-003")
def text(x,y,s,size=9,color=ink,bold=False,align="L"):
    face = "bold" if bold else "cn"
    c.setFont(face,size)
    c.setFillColor(HexColor(color))
    w = fm.stringWidth(s,face,size)/mm
    offset = {"L":0,"C":w/2,"R":w}[align]
    assert x-offset>=2 and x-offset+w<295,(s,w)
    c.drawString((x-offset)*mm,y*mm,s)
def rect(x,y,w,h,fill=None,edge=ink,lw=.25):
    if edge: c.setStrokeColor(HexColor(edge))
    if fill: c.setFillColor(HexColor(fill))
    c.setLineWidth(lw*mm)
    c.rect(x*mm,y*mm,w*mm,h*mm,stroke=bool(edge),fill=bool(fill))
def line(x,y,u,v,color=ink,lw=.25):
    c.setStrokeColor(HexColor(color))
    c.setLineWidth(lw*mm)
    c.line(x*mm,y*mm,u*mm,v*mm)
def dim(x1,y1,x2,y2,lab,vertical=False):
    line(x1,y1,x2,y2,gray,.19)
    for x,y in [(x1,y1),(x2,y2)]:
        line(x-.9,y-.9,x+.9,y+.9,gray,.24)
    if not vertical: text((x1+x2)/2,y1+1.6,lab,8.5,gray,True,"C")
    else: text(x1-1.6,(y1+y2)/2-1.,lab,8.5,gray,True,"R")
def frame(i,title,subtitle,scale):
    rect(7,7,283,196,None,ink,.38)
    text(13,192,title,16,ink,True)
    text(13,185,subtitle,9,gray)
    text(284,193,"MAG  /  003     "+("B" if reserve else "A")+"    R1",11,teal,True,"R")
    text(284,185,"名义尺寸    mm    ·    "+scale,9,gray,False,"R")
    line(7,181,290,181,ink,.35)
    line(7,21,290,21,ink,.35)
    text(13,12.4,"试制图    /    2026-12-13     ·     未做收缩与设备补偿",9,ink,True)
    text(149,12.4,"标签     "+digest,9,gray,False,"C")
    line(210,14,230,14,ink,.55)
    line(210,12.8,210,15.2); line(230,12.8,230,15.2)
    text(234,12.5,"校尺 20 mm",8.3,gray)
    text(284,12.4,f"0{i}   /   03",10,ink,True,"R")
def section(x0,y0,k,labels=True):
    for j,i in np.ndindex(a.shape):
        t = types[j,i]
        rect(x0+i*k,y0+j*k,k,k,colors[t] if t and labels else white if t in (0,3,4) else "#ABD8D7",None)
    for i in range(25):
        line(x0+k*i,y0,x0+k*i,y0+k*8,"#B0C4CD",.09)
        if i%2==0: text(x0+i*k,y0-4.6,str(i),7.7,gray,False,"C")
    for j in range(9):
        line(x0,y0+k*j,x0+k*24,y0+k*j,"#B0C4CD",.09)
        text(x0-2,y0+j*k-1,str(j),7.7,gray,False,"R")
    comp = types if labels else np.where((a==1)|(a==2),1,0)
    for j,i in zip(*np.where(comp)):
        for dj,di in [(1,0),(-1,0),(0,1),(0,-1)]:
            v = comp[j+dj,i+di] if 0<=j+dj<8 and 0<=i+di<24 else 0
            if v==comp[j,i]: continue
            x,y = x0+(i+int(di>0))*k,y0+(j+int(dj>0))*k
            line(x,y,x+abs(dj)*k,y+abs(di)*k,ink,.4 if v==0 else .22)
    for t,s in [(3,"B"),(4,"P")]:
        j,i = np.where(a==t)
        text(x0+k*(i.mean()+.5),y0+k*(j.mean()+.5)-1.3,s,10,white if labels else ink,True,"C")
    text(x0+24*k+3,y0-4.5,"X",9,teal,True)
    text(x0-2,y0+k*8+2.5,"Y",9,teal,True,"R")
def info(x,y,heading,rows):
    text(x,y,heading,10,teal,True)
    for i,s in enumerate(rows):
        text(x,y-6*(i+1),s,8.6,ink)
def save():
    c.showPage()

j,i = np.where(a>0)
xmin,xmax,ymin,ymax = int(i.min()),int(i.max())+1,int(j.min()),int(j.max())+1
w,h = xmax-xmin,ymax-ymin
frame(1,"01    外形、基准与嵌件通孔","未变形的材料坐标系。每格 1 × 1 mm，X 指向前进方向，Z 从打印平台向上。","主视 / 侧视  8∶1")
x,y,k = 32,95,8
section(x,y,k,False)
for u in (x+xmin*k,x+xmax*k): line(u,y+8*k+1,u,172,gray,.16)
dim(x+xmin*k,169,x+xmax*k,169,f"{w}   总长")
for v in (y+ymin*k,y+ymax*k): line(17,v,27,v,gray,.16)
dim(19,y+ymin*k,19,y+ymax*k,str(h),True)
rect(250,y+ymin*k,24,h*k,"#ABD8D7",ink,.35)
dim(250,169,274,169,"3   厚")
for u in (250,274): line(u,y+ymax*k+1,u,172,gray,.16)
text(262,87,"侧视  YZ",8.8,gray,False,"C")
text(13,77,"孔位表    /    原点为设计域左下角 (0, 0)，孔沿 Z 贯穿。孔位均取左下角。",10,teal,True)
for k,(title,bx) in enumerate(zip(["编号","对象","X","Y","宽 × 高 × 深","等效质量","用途"],[16,45,104,126,147,198,242])):
    text(bx,68,title,8.5,gray,True)
line(13,65,284,65,light)
for t,(ox,oy) in enumerate(holes):
    for val,bx in zip([("B","P")[t],("电池等效块","PCB 等效块")[t],str(ox),str(oy),
                       ("3 × 2 × 3","2 × 1 × 3")[t],("42.3 mg","10.8 mg")[t],"不随主体打印"],
                      [16,45,104,126,147,198,242]):
        text(bx,59-t*8,val,9,ink)
line(13,47,284,47,light)
text(13,38,f"外接 {w} × {h} × 3 mm     /     实体截面积 90 mm²     /     主体净体积 270 mm³     /     带两枚等效块总质量 384.6 mg",10,ink,True)
text(13,29,"body_fit.stl 仅供外形试装。孔与嵌件为零名义间隙。正式配合需先量测第 3 页试片，尺寸改动后重新核算仿真。",9,gray)
save()

frame(2,"02    分材料装配与磁化方向","XY 截面在 Z=0 至 3 mm 保持一致。相邻分件共用界面，分件位置以 materials.3mf 为准。","主视  8∶1")
section(32,101,8,True)
line(128,101,128,169,ink,.43)
text(128,172,"X = 12   磁化分界",9,ink,True,"C")
for i,t in enumerate([1,2,5,3,4]):
    yy = 158-12*i
    rect(234,yy,5,5,colors[t],None)
    text(242,yy+1,["软材","磁材  +X","磁材  −X","B  电池孔","P  PCB 孔"][i],9,ink,True)
for i,t in enumerate([1,2,5]):
    x = 13+92*i
    vol = int((types==t).sum()*3)
    key = {1:"soft",2:"mag_plus_x",5:"mag_minus_x"}[t]
    count = sum(z.startswith(key) for z in manifest["parts_mm3"])
    rect(x,64,85,19,"#F2F6F6",None)
    rect(x,64,1.7,19,colors[t],None)
    text(x+5,76,key,10,ink,True)
    text(x+5,68,f"{vol} mm³    /    {count} 个分件",9,gray)
info(13,55,"装配次序",["保持原坐标导入同一多零件对象，禁止各自居中。","单独的 body_fit.stl 与分件重叠，不能并打。",
    "B、P 为通孔。安装、胶层与封装需单独设计。","CAD 可按 section_mm.dxf 的独立图层取轮廓。"])
info(149,55,"参考磁化与仿真假设",["红区沿 +X，橙区沿 −X。方向按未变形材料坐标给出。","仿真假设参考磁化强度 55 kA/m。文件只标注分区。",
    "成型后须验证极性、磁矩、复合材料刚度及界面黏结。","切片几何通过不代表打印设备支持多材料或磁化工艺。"])
save()

frame(3,"03    孔位试片与开口浇注模","先用实际材料和设备做孔位量测。右图为主体外形工装，腔内无磁材分区隔板。","平面图  4∶1")
text(15,170,"试片     fit_coupon.stl     /     24 × 12 × 3",11,teal,True)
text(147,170,"模具     open_mold.stl     /     30 × 14 × 5",11,teal,True)
x,y,k = 20,108,4
rect(x,y,96,48,"#ABD8D7",ink)
rect(x-.3,y+44,4.3,4.3,white,None)
line(x,y+44,x+4,y+44); line(x+4,y+44,x+4,y+48)
for col,d in enumerate((0,.05,.1,.15)):
    for cy,(ww,hh) in zip((3,9),[(3,2),(2,1)]):
        rect(x+k*(3+col*6-ww/2-d),y+k*(cy-hh/2-d),k*(ww+2*d),k*(hh+2*d),white,ink)
    text(x+k*(3+col*6),y-6.5,f"{d:.2f}",8.6,ink,True,"C")
text(119,143,"P",9,ink,True); text(119,119,"B",9,ink,True)
text(68,95,"单边预留量  /  mm",8.8,gray,False,"C")
x,y = 151,103
rect(x,y,120,56,"#BED2DA",ink)
for j,i in np.argwhere((a==1)|(a==2)):
    rect(x+4*(3+i),y+4*(3+j),4,4,white,None)
for idx,(u,v) in enumerate(holes):
    text(x+4*(u+3+(1.5 if idx==0 else 1)),y+4*(v+3+(1 if idx==0 else .5))-1,"BP"[idx],7.2,ink,True,"C")
text(211,95,"白色为模腔    /    阴影为底座以上的实体",8.8,gray,False,"C")
line(13,88,284,88,light)
info(15,79,"如何读取试片",["左上缺口为方向标记。由左至右每侧增加 0、0.05、0.10、0.15 mm。",
   "孔中心 X = 3、9、15、21。下排 Y = 3，上排 Y = 9。",
   "孔宽、高各为相应名义尺寸加两倍单边预留量。",
   "记录实测孔宽高、插拔、黏结及固化收缩，再另立补偿版图纸。"])
info(147,79,"模具方向与限制",["平台放置面 Z = 0。底板 2 mm，模腔沿 +Z 开口，深 3 mm。",
   "腔体映射为 (X + 3, Y + 3)，两枚通孔芯柱保留。",
   "腔体净容积 270 mm³。无拔模斜度、浇口、分型与收缩补偿。",
   "用于外形试浇。先验证材料相容性、脱模和芯柱强度。"])
text(15,40,"切片记录",10,teal,True)
text(15,32,"层高 0.2 mm。试片 15 层，开口模 25 层。以 SVG 截面逐层核查面积、孔位与方向。按实际尺寸打印 PDF 后，量取页脚校尺。",9,gray)
save()
c.save()
pages = PdfReader(pdf).pages
assert len(pages)==3 and all(k in p.extract_text() and digest in p.extract_text()
                            for k,p in zip(["嵌件通孔","磁化方向","浇注模"],pages,strict=True))
print(pdf)
