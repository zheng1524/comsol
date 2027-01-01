"""Synchronized orthographic movies of MAG-019. Axes and all view limits are fixed within each comparison."""
import sys,subprocess,math
from functools import lru_cache
from PIL import Image, ImageDraw, ImageFont
import imageio_ffmpeg as ff
from replay19 import np,read,put,sha,A,S,STEP,TMP,INDEX,Path,data
from render19 import folder,MATERIALS

INK='#122F43';NOTE='#51677A';TEAL='#007E75';BLUE='#215DC1';RED='#C35326';BERRY='#BF1547'
GRID='#D5E2EA';PALE='#F5F9FB'
W=1760;PW=700;LEFT=(288,1030);TOP=186;FPS=20
# Xmin, Xmax, Ymin, Ymax, Zmax. All distances in mm, common scales across rows and projections.
SCENES={
 'six':('六周期运动对比','原网格 32 × 6 × 8    ·    同一磁场与充磁方向    ·    A、B 为送检替补',
    (25,165,-39,21,52),[
    ('H0','共同初形','B03',NOTE),('HA','纵向候选','A  ·  TS',BLUE),('HB','横向候选','B  ·  G1p',RED)]),
 'grid':('同一构型的两种网格','前四周期    ·    同一 B 构型、磁源与充磁方向    ·    横移方向反转',
    (25,165,-39,33,62),[
    ('G1p','粗网格','16 × 6 × 5',BLUE),('HB','原网格','32 × 6 × 8',RED)]),
 'update':('直接形态更新','粗网格 16 × 6 × 5    ·    同一初形与驱动    ·    TA、TB 是直接提案',
    (25,165,-42,20,54),[
    ('W1','共同初形','B03',NOTE),('TA','前进提案','A  ·  目标 +X',BLUE),('TB','左移提案','B  ·  目标 +Y',RED)]),
 'angles':('改形与调充磁角','粗网格 16 × 6 × 5    ·    TS 只改形，Mdiff、Mpair 只调磁向',
    (-5,155,-24,24,41),[
    ('W1','共同初形','B03',NOTE),('TS','巡检改形','原充磁角',BLUE),
    ('Mdiff','调角一','两芯 +15° / −15°',TEAL),('Mpair','调角二','153.43° / −22.77°',RED)]),
 'depth':('球心深度与起步','B03    ·    粗网格 16 × 6 × 5    ·    60 mm 工况有穿透与姿态告警',
    (10,150,-40,44,78),[
    ('P04','深度 76 mm','较远',NOTE),('P02','深度 68 mm','中间',BLUE),('P06','深度 60 mm','失稳案例',RED)])
}

@lru_cache(None)
def font(sz,bold):
    return ImageFont.truetype('C:/Windows/Fonts/msyh'+('bd' if bold else '')+'.ttc',sz)
def tx(d,x,y,s,sz=22,c=INK,b=False,h='lm'):
    d.text((x,y),s,font=font(sz,b),fill=c,anchor=h)
def oval(d,x,y,r,c,border=None):
    d.ellipse([x-r,y-r,x+r,y+r],fill=c,outline=border,width=2)
def xylist(p):return list(map(tuple,p))
def draw_axis(d,center,vec):
    v=np.array(vec,dtype=float)
    tip=center+v
    e=v/(np.linalg.norm(v)+1.e-12)
    ort=np.array([-e[1],e[0]])
    for c,w,k in [('white',8,17),(INK,5,14)]:
        end=tip+e*(k-14)
        d.line(xylist([center,tip-9*e]),fill=c,width=w)
        d.polygon(xylist([end,end-k*e+k*.48*ort,end-k*e-k*.48*ort]),fill=c)
    oval(d,*center,8,BERRY,'white')

def signed(a):
    return f'{a:+.2f}' if abs(a)>=.005 else '0.00'

class Plate:
    def __init__(self,key):
        self.key=key
        title,sub,lim,rows=SCENES[key];self.rows=rows
        x1,x2,y1,y2,z2=lim
        self.scale=scale=PW/(x2-x1)
        self.PH=ph=round((y2-y1)*scale)
        self.rh=rh=ph+26
        self.limits=[(x1,x2,y1,y2),(x1,x2,z2-(y2-y1),z2)]
        H=TOP+len(rows)*rh+100
        self.base=im=Image.new('RGB',(W,H+H%2),'white');d=ImageDraw.Draw(im)
        self.data=[];self.dims=im.size
        specs=[read(INDEX/(n+'.json'))['spec'] for n,*_ in rows]
        if key=='grid':
            assert specs[0]['hashes']==specs[1]['hashes']
        for s in specs:
            assert s['rig']==(dict(specs[0]['rig'],h=s['rig']['h']) if key=='depth' else specs[0]['rig'])
            if key!='angles':assert s['pose']==specs[0]['pose']
        self.T=T=specs[0]['rig']['T']
        self.cycles=cycles=min(s['driven'] for s in specs)
        self.frames=1+T*cycles//STEP
        self.duration=T*cycles
        self.title=title
        tx(d,30,44,title,38,INK,True)
        tx(d,31,92,sub,22,NOTE)
        tx(d,W-30,91,f'每圈 {T} ms     /     慢放 10 倍     /     单位 mm',22,NOTE,False,'rm')
        d.line((30,121,W-30,121),fill=GRID,width=5)
        tx(d,30,157,'累计位移与偏航',22,NOTE,True)
        for side,(axis,desc) in enumerate([('俯视   X–Y','+X → 前进     +Y ↑ 左侧'),('侧视   X–Z','+X → 前进     +Z ↑ 高度')]):
            x=LEFT[side]
            tx(d,x,157,axis,24,INK,True)
            tx(d,x+PW,157,desc,22,NOTE,False,'rm')
        for j,(n,name,desc,col) in enumerate(rows):
            cache=folder(n)
            meta=read(cache/'frames.json')
            g,pos,cm,direction,t,Tn=data(n)
            assert T==Tn and len(meta)==len(pos) and len(t)>=self.duration+1
            self.data.append((cache,meta,cm,direction,t))
            top=TOP+j*rh
            if j:d.line((29,top-13,W-30,top-13),fill=GRID,width=1)
            mid=top+ph/2
            compact=ph<240
            gap=32 if compact else 40
            y=mid-(88 if compact else 109)
            d.rounded_rectangle((28,y-14,35,y+14),3,fill=col)
            tx(d,46,y,name,24 if len(name)>6 else 27,col,True)
            tx(d,242,y,n,21,col,True,'rm')
            tx(d,46,y+(32 if compact else 39),desc,20,NOTE)
            dy=y+(71 if compact else 88)
            for k,lab in enumerate(['前进 X','左移 Y','机体左移','偏航变化']):
                tx(d,32,dy+gap*k,lab,21,NOTE)
            for side,(x0,lim) in enumerate(zip(LEFT,self.limits)):
                xx,xx2,bottom,high=lim
                d.rectangle((x0,top,x0+PW,top+ph),fill=PALE)
                ys=round(top+high*scale)
                if side:d.rectangle((x0,ys,x0+PW,top+ph),fill='#E1E9EE')
                for xxv in range(math.ceil(xx/10)*10,math.ceil(xx2),10):
                    xs=x0+round((xxv-xx)*scale)
                    d.line((xs,top,xs,top+ph),fill='#DFE8EE',width=1)
                    if j==len(rows)-1 and xxv%20==0:tx(d,xs,top+ph+21,str(xxv),19,NOTE,False,'mm')
                for z in range(math.ceil(bottom/10)*10,math.ceil(high),10):
                    if side and z<0:continue
                    v=round(top+(high-z)*scale)
                    d.line((x0,v,x0+PW,v),fill=('#A5BBC7' if z==0 else '#DFE8EE'),width=2 if z==0 else 1)
                    if z%20==0 and v>top+6 and v<top+ph-4:tx(d,x0-6,v,str(z),17,NOTE,False,'rm')
                if side:d.line((x0,ys,x0+PW,ys),fill='#647889',width=2)
        y=H-44
        d.line((28,y-36,W-30,y-36),fill=GRID,width=2)
        for x,c,lab in zip([34,208,368,528,677],MATERIALS,['水凝胶','磁芯 1','磁芯 2','电池','PCB']):
            d.rounded_rectangle([x,y-10,x+30,y+10],radius=4,fill=c)
            tx(d,x+42,y,lab,22,INK)
        oval(d,816,y,8,BERRY)
        tx(d,834,y,'质心与轨迹',21,INK)
        draw_axis(d,np.array([1022.,y]),[54,0])
        tx(d,1092,y,'机头方向',21,INK)
        tx(d,W-28,y,'固定相机   ·   内部部件叠加显示',21,NOTE,False,'rm')
    def draw(self,i):
        im=self.base.copy();d=ImageDraw.Draw(im)
        ms=i*STEP;period=min(self.cycles,max(1,(ms+self.T-1)//self.T))
        tx(d,W-30,44,f'第 {period} / {self.cycles} 圈      {ms:03} / {self.duration} ms',30,TEAL,True,'rm')
        d.line((30,121,30+(W-60)*ms/self.duration,121),fill=TEAL,width=5)
        for k in range(self.cycles+1):oval(d,30+(W-60)*k/self.cycles,121,6,TEAL if k*self.T<=ms else GRID)
        for j,((n,name,desc,col),(cache,meta,cm,direction,t)) in enumerate(zip(self.rows,self.data)):
            top=TOP+j*self.rh;mid=top+self.PH/2
            gap=32 if self.PH<240 else 40
            dy=mid-(17 if self.PH<240 else 21)
            delta=cm[ms]-cm[0]
            vals=[signed(delta[0]),signed(delta[1]),signed(t['bz'][0]-t['bz'][ms]),f"{t['yaw'][0]-t['yaw'][ms]:+.1f}°"]
            for k,val in enumerate(vals):
                tx(d,242,dy+gap*k,val,24,col if k<2 else INK,True,'rm')
            for side,(x0,lim) in enumerate(zip(LEFT,self.limits)):
                x1,x2,bot,high=lim;lo,hi=meta[i][side]
                x=x0+round((lo[0]-x1)*self.scale)
                y=top+round((lo[1]+high)*self.scale)
                sw=round((hi[0]-lo[0])*self.scale);sh=round((hi[1]-lo[1])*self.scale)
                assert x>=x0 and y>=top and x+sw<=x0+PW+1 and y+sh<=top+self.PH+1,(n,i,side,lo,hi,lim)
                with Image.open(cache/f'{i:03}_{side}.png') as raw:
                    obj=raw.resize((sw,sh),Image.Resampling.LANCZOS)
                    im.paste(obj,(x,y),obj)
                xy=cm[:ms+1,[0,1+side]]*[self.scale,-self.scale]+[x0-x1*self.scale,top+high*self.scale]
                if ms:
                    d.line(xylist(xy),fill='white',width=5)
                    d.line(xylist(xy),fill=BERRY,width=3)
                for end in range(0,ms,self.T):oval(d,*xy[end],4,BERRY,'white')
                draw_axis(d,xy[-1],direction[i,[0,1+side]]*[12*self.scale,-12*self.scale])
                if side:
                    load=t['N_by_W'][ms]
                    c=RED if load>9 or load<1.e-8 else NOTE
                    state='近零支撑' if load<1.e-8 else ('支撑力 < 0.01 × 自重' if load<.005 else f'支撑力  {load:.2f} × 自重')
                    tx(d,x0+14,top+22,state,19,c,True)
        return im

def encode(key):
    plate=Plate(key)
    height=round(plate.dims[1]*.65)
    size=(round(W*.65),height)
    print('render',key,plate.dims,plate.frames,flush=True)
    raw=TMP/(key+'_motion.mp4');target=A/(key+'.mp4')
    # Shared palette across time keeps the static grid and material colors stable.
    samples=Image.new('RGB',(size[0]*2,height*2))
    for j,t in enumerate((0,plate.frames//3,plate.frames*2//3,plate.frames-1)):
        samples.paste(plate.draw(t).resize(size,Image.Resampling.LANCZOS),(j%2*size[0],j//2*height))
    palette=samples.quantize(colors=230,method=Image.Quantize.MEDIANCUT,dither=Image.Dither.NONE)
    frames=[]
    writer=ff.write_frames(str(raw),plate.dims,fps=FPS,codec='libx264',quality=8,macro_block_size=1,
          output_params=['-threads','3','-movflags','+faststart'])
    writer.send(None)
    try:
        for i in range(plate.frames):
            img=plate.draw(i)
            writer.send(np.asarray(img))
            if i%2==0:
                small=img.resize(size,Image.Resampling.LANCZOS)
                frames.append(small.quantize(palette=palette,dither=Image.Dither.NONE))
    finally:writer.close()
    assert ff.count_frames_and_secs(str(raw))[0]==plate.frames
    raw.replace(target)
    preview=TMP/(key+'_motion.gif')
    frames[0].save(preview,format='GIF',save_all=True,append_images=frames[1:],
             duration=[100]*(len(frames)-1)+[1600],loop=0,disposal=1,optimize=False)
    with Image.open(preview) as g:
        assert g.n_frames==len(frames) and g.size==size and g.info['loop']==0
        for j in range(g.n_frames):
            g.seek(j)
            assert g.info['duration']==(1600 if j==len(frames)-1 else 100)
            if j in (0,len(frames)//2,len(frames)-1):
                diff=np.abs(np.array(g.convert('RGB'),dtype=int)-np.array(frames[j].convert('RGB'),dtype=int))
                assert diff.max()==0
    preview.replace(target.with_suffix('.gif'))
    meta=read(A/'samples.json')['cases']
    rec=dict(title=plate.title,solver='COMSOL 6.1',runs=[dict(id=n,description=name,detail=desc,
            source=meta[n]) for n,name,desc,c in plate.rows],field_period_ms=plate.T,cycles=plate.cycles,
            raw_start_ms=2*plate.T,relative_to='start of drive after two preload periods',
            world_axes=['X','-Z','Y'],XY_XZ_limits_mm=plate.limits,px_per_mm=plate.scale,
            playback_slowdown=10,trajectory_stride_ms=1,
            mp4=dict(frames=plate.frames,fps=FPS,dt_ms=STEP,size=plate.dims,sha=sha(target)),
            gif=dict(frames=len(frames),dt_ms=2*STEP,last_hold_ms=1600,size=size,sha=sha(target.with_suffix('.gif'))))
    put(target.with_suffix('.json'),rec)
    print('complete',key,target.stat().st_size,target.with_suffix('.gif').stat().st_size,flush=True)

if __name__=='__main__':
    for key in sys.argv[1:] or SCENES:
        encode(key)
