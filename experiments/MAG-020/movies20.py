"""Rebuild MAG-020 animation from archived COMSOL field samples only.
Use --extract once on the original solver computer to bind the nodes to the log.
"""
import sys, math
from measure20 import support, record, seed, JOB, INDEX, HERE, PLAN, read, put, sha, np
from seed20 import TMP
import replay19 as rep, render19 as ren, film19 as film
from film19 import tx, oval, W, INK, NOTE, GRID, PALE, BLUE, TEAL, RED, Image, ImageDraw, STEP, xylist

A=HERE/'animation';S=A/'samples';S.mkdir(parents=True,exist_ok=True)
for mod in (rep,ren,film):
    mod.A=A;mod.S=S;mod.TMP=TMP;mod.INDEX=INDEX
rep.PLAN=PLAN;rep.JOB=JOB
rep.trajectory=lambda n:record(n)[:3]
rep.design=lambda q:seed(q['root'])
basic=film.Plate
def extract(ids):
    info=A/'samples.json'
    doc=read(info) if info.exists() else dict(step_ms=STEP,unit_mm=1.e-6,source_axes='X,Z,-Y',cases={})
    for n in ids:
        if n not in doc['cases']:
            doc['cases'][n]=rep.extract(n)
            put(info,doc)
        rep.data(n)
        print('verified',n,doc['cases'][n]['frames'],'COMSOL frames',flush=True)
def limits(ids):
    pts=[]
    for n in ids:
        ren.render(n)
        pts.append(np.array(read(ren.folder(n)/'frames.json')))
    arr=np.concatenate(pts)
    xmin=math.floor((arr[:,:,:,0].min()-4)/5)*5
    xmax=math.ceil((arr[:,:,:,0].max()+5)/5)*5
    ymag=max(18,math.ceil(abs(arr[:,0,:,1]).max()+4))
    ztop=math.ceil(-arr[:,1,0,1].min()+6)
    zlow=math.ceil(arr[:,1,1,1].max()+3)
    ymag=max(ymag,math.ceil((ztop+zlow)/2),math.ceil(.183*(xmax-xmin)))
    return xmin,xmax,-ymag,ymag,2*ymag-zlow

class TracePanel(basic):
    """Plot 1 ms traces with a moving cursor. Never infer contact from the picture."""
    def __init__(self,key):
        super().__init__(key)
        n=self.rows[0][0]
        t,T,m,u=support(n)
        assert len(t)==self.duration+1
        dX=t['X']-t['X'][0]
        tilt=np.rad2deg(np.arccos(u['nz'].clip(-1,1)))
        self.rear=u['rear_W'];self.front=u['front_W']
        N=t['N_by_W']
        self.lines=[('累计前进',dX,' mm',TEAL),('PCB 倾角',tilt,'°',BLUE),('总支撑力',N,' 倍',INK)]
        self.beg=self.dims[1]-82
        extra=416
        im=Image.new('RGB',(W,self.dims[1]+extra),'white')
        im.paste(self.base.crop((0,0,W,self.beg)))
        im.paste(self.base.crop((0,self.beg,W,self.dims[1])),(0,self.beg+extra))
        self.base=im;self.dims=im.size
        d=ImageDraw.Draw(im)
        yy=self.beg+30
        tx(d,32,yy,'同步读数',23,INK,True)
        tx(d,291,yy,'PCB 倾角按板面法线与竖直方向的夹角计算',21,NOTE)
        tx(d,1026,yy,'支撑力按自重归一化',21,NOTE)
        for k,(name,col) in enumerate([('后半部','#008676'),('前半部','#df902f')]):
            x=1382+177*k
            d.rounded_rectangle((x,yy-9,x+28,yy+9),4,fill=col)
            tx(d,x+38,yy,name,21,INK)
        self.x=xx=np.linspace(310,1718,len(t))
        self.xy=[]
        for j,(name,v,unit,c) in enumerate(self.lines):
            y=self.beg+61+j*105
            finish=y+86
            tx(d,30,y+20,name,22,NOTE,True)
            low=min(0.,math.floor(v.min()));high=max(1.,math.ceil(v.max()))
            def level(z):return finish-(z-low)*86/(high-low)
            for k in range(self.cycles):
                d.rectangle((xx[k*T],y,xx[(k+1)*T],finish),fill=PALE if k%2==0 else '#edf3f6')
                if j==2:
                    tx(d,xx[k*T],finish+27,str(k*T),19,NOTE,False,'mm')
            for i in (low,high):
                tx(d,xx[0]-15,level(i),f'{i:.0f}',19,NOTE,False,'rm')
            if low<0:d.line((xx[0],level(0),xx[-1],level(0)),fill='#a9bac8',width=1)
            if j==2:
                tx(d,xx[-1],finish+27,str(self.duration),19,NOTE,False,'mm')
                tx(d,30,finish+27,'驱动时间 / ms',20,NOTE)
                # Stacked rear + fore, sum is the black trace.
                for u0,u1,col in [(np.zeros_like(N),self.rear,'#36a99a'),(self.rear,N,'#e9a442')]:
                    poly=np.concatenate((np.c_[xx,level(u0)],np.c_[xx,level(u1)][::-1]))
                    d.polygon(xylist(poly),fill=col)
            coords=np.c_[xx,level(v)];self.xy.append(coords)
            d.line(xylist(coords),fill=c if j==2 else ['#8fc8bd','#96b3de'][j],width=2 if j==2 else 3)
            for k in range(self.cycles+1):
                d.line((xx[k*T],y,xx[k*T],finish),fill='#a4bac9',width=1)
    def draw(self,i):
        out=super().draw(i)
        d=ImageDraw.Draw(out)
        ms=i*STEP
        for j,(name,v,unit,c) in enumerate(self.lines):
            y=self.beg+61+j*105
            xy=self.xy[j];u,w=xy[ms]
            if ms and j<2:d.line(xylist(xy[:ms+1]),fill=c,width=4)
            d.line((u,y-1,u,y+87),fill=film.BERRY,width=2)
            oval(d,u,w,6,film.BERRY,'white')
            tx(d,30,y+59,f'{v[ms]:.2f}'+unit,26,c,True)
        return out

class TurnPanel:
    """Two verified single-case views with identical axes. Keep the two distinct inputs."""
    def __init__(self,key):
        self.title,sub,lim,self.rows=film.SCENES[key]
        self.pl=[]
        for j,row in enumerate(self.rows):
            name=f'{key}_{j}'
            film.SCENES[name]=(self.title,sub,lim,[row])
            self.pl.append(basic(name))
        p,q=self.pl
        assert (p.T,p.duration,p.frames,p.dims)==(q.T,q.duration,q.frames,q.dims)
        for k in ['T','duration','frames','limits','scale','cycles']:setattr(self,k,getattr(p,k))
        self.inc=p.rh+p.rh%2
        self.dims=(W,p.dims[1]+self.inc+144)
        self.base=Image.new('RGB',self.dims,'white')
        self.cut=film.TOP+p.PH+2
        self.plot=p.dims[1]+self.inc-78
        self.base.paste(p.base.crop((0,p.dims[1]-82,W,p.dims[1])),(0,self.dims[1]-82))
        d=ImageDraw.Draw(self.base);y=self.plot+12
        tx(d,30,y+26,'累计前进 / mm',23,INK,True)
        tx(d,30,y+69,'按相同时间比较',20,NOTE)
        vv=[pp.data[0][2][:,0]-pp.data[0][2][0,0] for pp in self.pl]
        lo=math.floor(min(v.min() for v in vv));hi=math.ceil(max(v.max() for v in vv))
        xx=np.linspace(310,1708,self.duration+1)
        def sy(v):return y+96*(hi-v)/(hi-lo)
        for z in (lo,0,hi):
            tx(d,289,sy(z),str(z),18,NOTE,False,'rm')
            d.line((310,sy(z),1708,sy(z)),fill=GRID if z else '#96a9b8',width=2)
        for k in range(self.cycles+1):
            x=xx[k*self.T]
            d.line((x,y,x,y+96),fill=GRID,width=1)
            tx(d,x,y+116,str(k*self.T)+' ms',17,NOTE,False,'mm')
        self.xy=[np.column_stack([xx,sy(v)]) for v in vv]
        for pts,c in zip(self.xy,['#e9b6a4','#a0d7cd']):d.line(xylist(pts),fill=c,width=3)
    def draw(self,i):
        f=self.base.copy()
        k=self.cut;h=self.pl[0].dims[1]
        f.paste(self.pl[0].draw(i).crop((0,0,W,k)))
        f.paste(self.pl[1].draw(i).crop((0,film.TOP,W,h-82)),(0,self.inc+film.TOP))
        d=ImageDraw.Draw(f);j=i*STEP
        d.line((30,k+10,W-30,k+10),fill=GRID,width=1)
        for pts,row in zip(self.xy,self.rows):
            if j:d.line(xylist(pts[:j+1]),fill=row[-1],width=4)
            oval(d,*pts[j],6,row[-1],'white')
        return f

def render(key,ids):
    lim=limits(ids)
    spec=[read(INDEX/(n+'.json'))['spec'] for n in ids]
    root=spec[0]['root']
    direction='反向旋转' if spec[0]['rig']['rotation'].startswith('CCW') else '原转向'
    assert all(s['root']==root and s['hashes']==spec[0]['hashes'] for s in spec)
    lev=['原网格' if s['level']=='H' else '粗网格' for s in spec]
    if key=='turn':
        assert len(ids)==2
        r1,r2=spec
        assert {k:v for k,v in r1.items() if k not in ('rig','name')}=={k:v for k,v in r2.items() if k not in ('rig','name')}
        assert r2['rig']==dict(r1['rig'],rotation='CCW +Z view') and r1['rig']['rotation']=='CW +Z view'
        assert read(INDEX/(ids[0]+'.json'))['mesh_sha']==read(INDEX/(ids[1]+'.json'))['mesh_sha']
        title=f'{root}    只改变球磁源的旋转方向'
        sub='COMSOL 6.1    /    粗网格    /    球心 (50, 0, −79) mm    /    静态预加载相同'
        rows=[(ids[0],'原转向','+Z → +X → −Z',RED),(ids[1],'反转','+Z → −X → −Z',TEAL)]
        film.Plate=TurnPanel
    elif key in ('depth','slower'):
        assert len(ids)==2 and len(set(lev))==1
        title=f'{root}    球心深度对运动的影响'
        sub='COMSOL 6.1     /     同一初形与驱动周期     /     两圈预加载结束后开始计时'
        rows=[(n,f"深 {s['rig']['h']} mm",g,c) for n,s,g,c in zip(ids,spec,lev,[TEAL,BLUE])]
        class Depth(basic):
            def __init__(self,k):
                film.SCENES['depth']=film.SCENES[k]
                super().__init__('depth')
        film.Plate=Depth
    elif key=='grid':
        assert len(ids)==2 and len(set(lev))==2
        title=f'{root}    两种网格下的同一初形'
        sub=f'COMSOL 6.1     /     磁源{direction}，相同充磁方向     /     比较共同的驱动时间段'
        rows=[(n,g,'16 × 6 × 5' if s['level']=='L' else '32 × 6 × 8',c) for n,s,g,c in zip(ids,spec,lev,[BLUE,TEAL])]
        film.Plate=basic
    else:
        assert len(ids)==1
        h=spec[0]['rig']['h']
        title=f'{root}    运动、板面倾角与前后支撑'
        x=spec[0]['rig']['x']
        sub=f'COMSOL 6.1     /     球心 ({x}, 0, −{h}) mm     /     磁源{direction}     /     两圈预加载后起算'
        if key in ('slow_start','near_stall'):
            sub=f'COMSOL 6.1     /     球心 ({x}, 0, −{h}) mm     /     两圈预加载结束后开始计时'
        rows=[(ids[0],lev[0],'32 × 6 × 8' if spec[0]['level']=='H' else '16 × 6 × 5',TEAL)]
        film.Plate=TracePanel
    film.SCENES[key]=(title,sub,lim,rows)
    film.encode(key)

if __name__=='__main__':
    key,*ids=sys.argv[1:]
    if key=='--extract':extract(ids)
    else:render(key,ids)
