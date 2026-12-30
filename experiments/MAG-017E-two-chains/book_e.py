"""Render a Chinese PDF and a Markdown companion from the same evidence."""
from pathlib import Path
import json,csv,os,re
from reportlab.pdfgen.canvas import Canvas
from reportlab.lib.pagesizes import A4
from reportlab.lib.colors import HexColor
from reportlab.pdfbase import pdfmetrics as fm
from reportlab.pdfbase.ttfonts import TTFont
from PIL import Image
E=Path(__file__).resolve().parent
S=E/'study'
DEST=E/'output'/'pdf'
DEST.mkdir(exist_ok=True,parents=True)
FONTS=Path(os.environ.get('WINDIR','C:/Windows'))/'Fonts'
for name,font in [('R','msyh.ttc'),('B','msyhbd.ttc')]:
    fm.registerFont(TTFont(name,str(FONTS/font),subfontIndex=0))
W,H=A4
INK='#112f43';BODY='#233e4e';FADE='#4d6877';TEAL='#00746c';LIGHT='#e9f4f1';BG='#f1f5f7';RED='#ab4221';GRID='#d2dfe4';WHITE='#ffffff'
X=41;A=W-2*X
def js(path):return json.loads((S/path).read_text(encoding='utf-8-sig'))
def table(path):
    with (S/path).open(encoding='utf-8-sig') as f:return list(csv.DictReader(f))
def width(txt,sz,font='R'):return fm.stringWidth(str(txt),font,sz)
def wrap(s,sz,w,font='R'):
    lines=[];line=''
    for k in re.findall(r'\n|[+−\-]?\d+(?:\.\d+)? (?:mm/s|mm³|mN·s|mm|μm|ms|rpm|mT|Hz|μN|GPU|g)|[A-Za-z0-9_+\-./%°×−]+|.',str(s)):
        if k=='\n':lines.append(line);line='';continue
        if width(k,sz,font)>w:
            if line:lines.append(line);line=''
            for letter in k:
                if width(line+letter,sz,font)>w:lines.append(line);line=''
                line+=letter
            continue
        if width(line+k,sz,font)>w:
            if k in '。？！》）】，、”」％：' and line and line[-1].isascii():
                last=re.search(r'[a-zA-Z0-9.μ/°%+−-]+$',line)
                if last and last.start()>0:lines.append(line[:last.start()].rstrip());line=last[0]
                else:lines.append(line.rstrip());line=''
            elif k in '。？！》）】，、”」％：' or line.endswith(('（','“','《','【')):
                lines.append(line[:-1].rstrip());line=line[-1]
            else:lines.append(line.rstrip());line=''
        if line or not k.isspace():line+=k
    if line:lines.append(line.rstrip())
    return lines
def small(s):return re.sub(r'\s+',' ',s).strip()
class Book:
    def __init__(self,path,caption):
        self.path=DEST/path;self.c=Canvas(str(self.path),pagesize=A4,pageCompression=1,invariant=1)
        self.c.setTitle('双磁芯软体机器人如何获得稳定的净前进')
        self.c.setAuthor('MAG 研究记录')
        self.c.setSubject('核心创意、证据、因果对照与新研究框架')
        self.md=[];self.page=0;self.caption=caption
    def rect(self,x,y,w,h,c):
        self.c.setFillColor(HexColor(c));self.c.rect(x,H-y-h,w,h,stroke=0,fill=1)
    def rule(self,y,c=GRID):self.rect(X,y,A,.7,c)
    def txt(self,x,y,s,sz=10,col=BODY,font='R',right=False):
        self.c.setFillColor(HexColor(col));self.c.setFont(font,sz)
        if right:self.c.drawRightString(x,H-y-sz,str(s))
        else:self.c.drawString(x,H-y-sz,str(s))
    def link(self,x,y,s,url,sz=9.2,col=TEAL):
        self.txt(x,y,s,sz,col)
        w=width(s,sz)
        self.c.linkURL(url,(x,H-y-sz-3,x+w,H-y+2),relative=0,thickness=0)
        return w
    def finish(self):
        print('p%02d %s y%.1f'%(self.page,self.title,self.y),flush=True)
        assert self.y<783,'page overflow '+self.title
        self.rule(790)
        self.txt(X,801,'MAG-017E     /     '+self.caption,8.3,FADE)
        self.txt(W-X,800,f'{self.page:02d}',10,INK,'B',True)
        self.c.showPage()
    def new(self,part,title,sub='',cover=False):
        if self.page:self.finish()
        self.page+=1;self.title=title;self.y=61
        self.c.bookmarkPage('p'+str(self.page));self.c.addOutlineEntry(title,'p'+str(self.page),level=0)
        self.rect(X,29,17,3,TEAL)
        self.txt(X+25,22,f'{self.page:02d}     '+part.split('     ',1)[-1],9.4,TEAL,'B')
        self.txt(W-X,22,'双磁芯软体机器人     /     研究进展',9.2,FADE,'R',True)
        self.rule(45)
        sz=22 if not cover else 24
        assert width(title,sz,'B')<A,title
        self.txt(X,self.y,title,sz,INK,'B');self.y+=sz+13
        self.md.append(('# ' if cover else '## ')+title)
        if sub:self.p(sub,sz=11.4,col=FADE)
    def end(self):
        self.finish();self.c.save()
        (E/'REPORT_zh.md').write_bytes(('\n\n'.join(self.md)+'\n').encode('utf8'))
    def body(self,x,y,txt,w,sz,col,font='R',lead=None):
        dy=lead or 1.55*sz
        for line in wrap(txt,sz,w,font):
            self.txt(x,y,line,sz,col,font);y+=dy
        return y
    def p(self,s,sz=11.35,col=BODY,space=10):
        self.y=self.body(X,self.y,s,A,sz,col)+space;self.md.append(s)
    def sub(self,title):
        self.y+=5
        self.txt(X,self.y,title,13.3,INK,'B')
        self.y+=24
        self.md.append('### '+title)
    def box(self,title,s,alert=False):
        sz=10.55;lead=16.4
        h=40+lead*len(wrap(s,sz,A-29))
        self.rect(X,self.y,A,h,'#fcf1eb' if alert else LIGHT)
        self.rect(X,self.y,3,h,RED if alert else TEAL)
        self.txt(X+14,self.y+8,title,11.8,RED if alert else TEAL,'B')
        self.body(X+14,self.y+29,s,A-29,sz,BODY,lead=lead)
        self.y+=h+12;self.md.append('**'+title+'**\n\n'+s)
    def figure(self,path,caption,maxh=315):
        with Image.open(E/path) as im:width,height=im.size
        w=min(A,maxh*width/height)
        h=w*height/width
        self.c.drawImage(str(E/path),X+.5*(A-w),H-self.y-h,w,h,mask='auto')
        self.y+=h+4
        self.y=self.body(X,self.y,caption,A,9,FADE)+9
        self.md.append(f'![{caption}]({path})\n\n'+caption)
    def table(self,header,rows,ratios,sz=9.6):
        assert len(ratios)==len(header)
        ww=[A*i/sum(ratios) for i in ratios]
        sz+=.5 if self.page not in (6,7,8) else 0.
        pad=6;lead=sz*1.52
        md=['|'+'|'.join(header)+'|','|'+'---|'*len(header)]
        for i,r in enumerate([header]+rows):
            assert len(r)==len(header)
            if i:md.append('|'+'|'.join(str(s) for s in r)+'|')
            def face(j):return 'B' if i==0 or j==0 else 'R'
            h=max(len(wrap(t,sz,ww[j]-2*pad,face(j))) for j,t in enumerate(r))*lead+10
            self.rect(X,self.y,A,h,INK if i==0 else (BG if i%2 else WHITE))
            self.rule(self.y+h,GRID)
            for j,t in enumerate(r):
                self.body(X+sum(ww[:j])+pad,self.y+4,str(t),ww[j]-2*pad,sz,
                     WHITE if i==0 else (INK if j==0 else BODY),face(j),lead)
            self.y+=h
        self.y+=11;self.md.append('\n'.join(md))
    def refs(self,*items):
        x=X;y=self.y
        for label,url in items:
            if x+width(label,9.2)>W-X+1:x=X;y+=16
            x+=self.link(x,y,label,url)+18
        self.y=y+23
        self.md.append(' · '.join(f'[{a}]({b})' for a,b in items))
    def stats(self,items):
        w=A/len(items)
        self.rule(self.y)
        for i,(value,label,col) in enumerate(items):
            self.txt(X+i*w,self.y+8,value,17,col,'B')
            self.txt(X+i*w,self.y+34,label,9.1,FADE)
        self.y+=57;self.rule(self.y);self.y+=13
        self.md.append(' · '.join(f'**{v}** {label}' for v,label,_ in items))
