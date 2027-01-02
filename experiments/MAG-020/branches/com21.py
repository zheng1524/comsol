"""World and heading-relative COM trajectories from the immutable 1 ms CSV exports.

Run with --low or --high. This program reads simulation records only and never
loads COMSOL, regenerates a design, or chooses an endpoint.
"""
from pathlib import Path
from functools import lru_cache
import csv, hashlib, json, math, sys
import numpy as np
from PIL import Image, ImageDraw, ImageFont

HERE=Path(__file__).resolve().parent
B=HERE/'results'
A=HERE/'animation'
CHOICES=B/'choices'
T=120
INK='#122F43'
NOTE='#50687d'
GRID='#dce6ed'
ACCENT='#007e75'
PAPER='#ffffff'
LIGHT='#f5f9fb'
COLORS=['#41586c','#1763cf','#c9501c','#8542a0']
KEYS=['K1','A','B','C']
LABELS=['初形 K1','A  推进','B  左移','C  稳板']
S=2
W,H=1280,864
def read(p):
    return json.loads(p.read_text(encoding='utf-8-sig'))
def digest(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()
def load_case(n,high):
    d=HERE.parent/'results' if n in ('HC','LC') else B
    p=d/'traces'/f'{n}.csv'
    spec=read(d/'native'/f'{n}.json')['spec']
    m=read(d/'metrics'/f'{n}.json')
    q=read(B/'summary'/f'{n}.json')
    assert m['solved'] and m['timing']['rc']==0 and m['trace_sha']==digest(p)
    assert spec['level']==('H' if high else 'L') and spec['rig']['T']==T and spec['driven']==(6 if high else 4)
    raw=np.genfromtxt(p,delimiter=',',names=True)
    np.testing.assert_array_equal(raw['ms'],np.arange((2+spec['driven'])*T+1))
    a=raw[2*T:]
    # Solver XYZ maps to physical (X, -Z, Y). Origin is each COM at drive onset.
    xyz=np.column_stack((a['X'], -a['Z'], a['Y']))
    xyz-=xyz[0]
    # Rotate every 1 ms increment with its absolute midpoint heading. The
    # net change of yaw displayed in the figure is relative to drive onset.
    h=np.deg2rad(-a['yaw'])
    hm=(h[1:]+h[:-1])/2
    c,s=np.cos(hm),np.sin(hm)
    dx,dy=np.diff(xyz[:,:2],axis=0).T
    uv=np.r_[[[0.,0.]],np.cumsum(np.column_stack((dx*c+dy*s,-dx*s+dy*c)),axis=0)]
    np.testing.assert_allclose(uv,np.c_[a['bx']-a['bx'][0],a['bz'][0]-a['bz']],atol=3.e-7,rtol=0)
    out=np.c_[xyz,uv,np.rad2deg(h-h[0])]
    for i,v in enumerate(np.diff(out[::T],axis=0),1):
        r=q['c'+str(i)]
        np.testing.assert_allclose(v[[0,1,3,4]], [r['X'],r['Y'],r['forward'],r['left']],atol=5e-7,rtol=0)
        np.testing.assert_allclose(np.ptp(xyz[(i-1)*T:i*T+1,2]),r['swing_z'],atol=1.e-8)
    np.testing.assert_allclose(np.ptp(xyz[:,2]),q['full']['swing_z'],atol=1.e-8)
    assert np.isfinite(out).all()
    return out,spec,m['trace_sha']
def series(high):
    parents=read(CHOICES/'round3.json')['parents']
    selected=read(CHOICES/'endpoints.json')['high'] if high else parents
    assert set(selected)==set('ABC')
    ids=['HC' if high else 'LC']+[selected[b] for b in 'ABC']
    rows=[load_case(n,high) for n in ids]
    for j,(arr,spec,_) in enumerate(rows):
        assert spec['pose']==rows[0][1]['pose'] and spec['rig']==rows[0][1]['rig']
        if j:assert spec['hashes']==read(B/'design'/f'{KEYS[j]}3.json')['hashes']
    return np.array([r[0] for r in rows]),ids,[r[2] for r in rows]
def tickfmt(v):
    return '0' if abs(v)<1.e-7 else f'{v:g}'
def num(v):
    return '0.00' if abs(v)<.005 else f'{v:+.2f}'.replace('-','−')
def axis(values,nticks=4):
    lo=min(values.min(),0.)
    hi=max(values.max(),0.)
    span=max(hi-lo,.01)
    power=10**math.floor(math.log10(span/nticks))
    step=next(x*power for x in (1.,1.25,1.5,2.,2.5,3.,4.,5.,6.,8.,10.) if x*power>=span/nticks)
    start=math.floor(lo/step) if lo<-.15*step else 0
    end=math.ceil(hi/step) if hi>.15*step else 0
    grid=[j*step for j in range(start,end+1)]
    return min(lo-.055*span,grid[0]-.025*span),max(hi+.055*span,grid[-1]+.025*span),grid
@lru_cache(None)
def font(size,bold=False):
    return ImageFont.truetype('C:/Windows/Fonts/msyh'+('bd' if bold else '')+'.ttc',size*S)
def label(d,x,y,s,size=17,col=NOTE,bold=False,anchor='lm'):
    d.text((round(S*x),round(S*y)),str(s),fill=col,font=font(size,bold),anchor=anchor)
def line(d,pts,c=GRID,w=1):
    if len(pts)>1:d.line([tuple(v) for v in np.rint(np.asarray(pts)*S).astype(int)],fill=c,width=round(S*w),joint='curve')
def circle(d,x,y,r,color,border=PAPER,stroke=1):
    d.ellipse(tuple(round(v*S) for v in (x-r,y-r,x+r,y+r)),fill=color,outline=border,width=round(stroke*S))
def rect(d,x,y,r,b,color):
    d.rounded_rectangle((x*S,y*S,r*S,b*S),radius=7*S,fill=color)
def time_axes(d,bounds,values,end,desc,bottom=False):
    x,y,r,b=bounds
    lo,hi,grid=axis(values)
    def point(v):return b-(v-lo)*(b-y)/(hi-lo)
    label(d,x,y-23,desc,19,INK,True)
    label(d,r,y-22,'mm',15,NOTE,False,'rm')
    rect(d,x,y,r,b,LIGHT)
    tpos=np.linspace(x,r,end+1)
    for i in range(end//T+1):
        t=i*T
        line(d,[(tpos[t],y),(tpos[t],b)])
        if bottom:label(d,tpos[t],b+19,t,14,NOTE,False,'mm')
    for v in grid:
        y0=point(v)
        line(d,[(x,y0),(r,y0)],'#96acbd' if abs(v)<1.e-7 else GRID,1.4 if abs(v)<1.e-7 else 1)
        label(d,x-10,y0,tickfmt(v),15,NOTE,False,'rm')
    return [(np.c_[tpos,point(v)]) for v in values]
def plane(d,data):
    x,y,r,b=868,194,1244,357
    label(d,x,y-23,'俯视轨迹',19,INK,True)
    label(d,r,y-22,'X、Y 等比例  /  mm',15,NOTE,False,'rm')
    rect(d,x,y,r,b,LIGHT)
    xmin,ymin=data.min(axis=(0,1))
    xmax,ymax=data.max(axis=(0,1))
    scale=min((r-x-36)/(xmax-xmin+.01),(b-y-34)/(ymax-ymin+.01))
    def xx(v):return (x+r)/2+scale*(v-(xmin+xmax)/2)
    def yy(v):return (b+y)/2-scale*(v-(ymin+ymax)/2)
    for a in range(-20,51,5):
        if x+6<=xx(a)<=r-6:
            line(d,[(xx(a),y),(xx(a),b)],GRID if a else '#9bafbf')
            label(d,xx(a),b+16,a,13,NOTE,False,'mm')
    for a in range(-20,21,2):
        if y+6<=yy(a)<=b-6:
            line(d,[(x,yy(a)),(r,yy(a))],GRID if a else '#9bafbf',1 if a else 1.5)
            label(d,x-8,yy(a),a,13,NOTE,False,'rm')
    label(d,x+12,y+14,'+Y 左',13,NOTE)
    label(d,r-10,b-14,'+X 前',13,NOTE,False,'rm')
    return [np.c_[xx(v[:,0]),yy(v[:,1])] for v in data]
def track(d,points,ms,color,r=4.8):
    line(d,points[:ms+1],color,2.7)
    for x,y in points[T:ms:T]:circle(d,x,y,3.2,color)
    circle(d,*points[ms],r,color,PAPER,1.3)
def paint(data,ids,high):
    end=data.shape[1]-1
    n=end//T
    img=Image.new('RGB',(W*S,H*S),PAPER);d=ImageDraw.Draw(img)
    label(d,35,42,'K1   质心运动分解',31,INK,True)
    grid='原网格 32 × 6 × 8' if high else '粗网格 16 × 6 × 5'
    label(d,36,83,f'COMSOL 6.1    /    {grid}    /    球心 (50, 0, −79) mm，反转    /    每圈 120 ms',17)
    label(d,W-36,83,'起转归零    /    慢放 10 倍',17,NOTE,False,'rm')
    line(d,[(35,103),(1245,103)],GRID,1.5)
    for j,x in enumerate((48,245,441,633)):
        line(d,[(x-12,129),(x+10,129)],COLORS[j],3.8)
        circle(d,x,129,4.3,COLORS[j])
        label(d,x+19,129,LABELS[j]+'  '+ids[j],17,COLORS[j],True)
    label(d,1245,129,'圆点为周期终点    /    各分量独立纵轴',15,NOTE,False,'rm')
    panels=[(70,194,791,343),(70,412,791,560),(70,631,791,778)]
    paths=[time_axes(d,box,data[:,:,j],end,desc,j==2) for j,(box,desc) in enumerate(zip(panels,
        ['X    前进位移','Y    左右位移     + 向左','Z    高度变化     + 向上']))]
    label(d,430,830,'起转后时间  /  ms',16,NOTE,False,'mm')
    line(d,[(820,166),(820,824)],GRID)
    xy=plane(d,data[:,:,:2])
    label(d,867,409,'当前质心位移',18,INK,True)
    label(d,1244,409,'mm',15,NOTE,False,'rm')
    for x,name in zip((1002,1120,1238),'XYZ'):label(d,x,443,name,16,NOTE,True,'rm')
    line(d,[(867,459),(1244,459)])
    for j,k in enumerate(KEYS):
        label(d,870,480+j*32,k,17,COLORS[j],True)
    extra=np.stack([data[2,:,1],data[2,:,4]])
    yRel=time_axes(d,(869,665,1243,778),extra,end,'B    世界与机体左移',True)
    for x,lab,c in [(870,'世界 Y',COLORS[2]),(988,'机体左移',ACCENT)]:
        line(d,[(x,619),(x+18,619)],c,3.2)
        label(d,x+25,619,lab,15,c,True)
    label(d,1056,830,'起转后时间  /  ms',16,NOTE,False,'mm')
    def frame(ms):
        im=img.copy();g=ImageDraw.Draw(im)
        label(g,1244,42,f'第 {min(n,1+max(0,ms-1)//T)} / {n} 圈       {ms:03d} / {end} ms',24,ACCENT,True,'rm')
        for bounds,curves in list(zip(panels,paths))+[((869,665,1243,778),yRel)]:
            x=curves[0][ms,0]
            line(g,[(x,bounds[1]),(x,bounds[3])],'#708b9b',1.4)
        for j in [0,3,1,2]:
            color=COLORS[j]
            for curves in paths:track(g,curves[j],ms,color)
            track(g,xy[j],ms,color,5.4)
            for v,x in zip(data[j,ms,:3],(1002,1120,1238)):
                label(g,x,480+j*32,num(v),18,color,True,'rm')
        for k,col in enumerate([COLORS[2],ACCENT]):track(g,yRel[k],ms,col)
        label(g,1242,619,f'偏航 {num(data[2,ms,5])}°',15,NOTE,True,'rm')
        return im
    return frame
def render(high):
    v,ids,sources=series(high)
    end=v.shape[1]-1
    key='com_high' if high else 'com_low'
    plot=paint(v,ids,high)
    png=A/(key+'.png');movie=A/(key+'.gif')
    table=B/(key+'.csv')
    archive=A/(key+'.json')
    if archive.exists() and all(p.exists() for p in (png,movie,table)):
        prev=read(archive)
        if (prev.get('cases')==ids and prev.get('source_sha256')==sources and
            prev.get('renderer_sha256')==digest(Path(__file__)) and
            all(digest(p)==prev.get(k+'_sha256') for k,p in [('png',png),('gif',movie),('data',table)])):
            print(key,'verified cached files',flush=True)
            return
    with table.open('w',encoding='utf-8',newline='') as stream:
        writer=csv.writer(stream,lineterminator='\n')
        writer.writerow(['branch','case','ms','x_mm','y_mm','z_mm','body_forward_mm','body_left_mm','yaw_deg'])
        for j,case in enumerate(ids):
            for ms,row in enumerate(v[j]):
                writer.writerow([KEYS[j],case,ms,*[f'{z:.10g}' for z in row]])
    plot(end).save(png)
    def small(t):return plot(t).resize((W,H),Image.Resampling.LANCZOS)
    pal=small(end).quantize(colors=234,method=Image.Quantize.MEDIANCUT,dither=Image.Dither.NONE)
    frames=[small(t).quantize(palette=pal,dither=Image.Dither.NONE) for t in range(0,end+1,10)]
    frames[0].save(movie,save_all=True,append_images=frames[1:],loop=0,disposal=1,optimize=False,
                   duration=[100]*(len(frames)-1)+[1800])
    with Image.open(movie) as image:
        assert image.n_frames==end//10+1 and image.size==(W,H)
        for i,frame in enumerate(frames):
            image.seek(i)
            assert image.info['duration']==(1800 if i==len(frames)-1 else 100)
            if i in (0,len(frames)//2,len(frames)-1):
                np.testing.assert_array_equal(np.asarray(image.convert('RGB')),np.asarray(frame.convert('RGB')))
    meta=dict(cases=ids,source_sha256=sources,renderer_sha256=digest(Path(__file__)),origin_ms=2*T,
        world_axes=['X','-Z','Y'],step_ms=1,
        gif_stride_ms=10,playback_slowdown=10,period_ms=T,cycles=end//T,frames=len(frames),
        data_sha256=digest(table),gif_sha256=digest(movie),png_sha256=digest(png))
    (A/(key+'.json')).write_text(json.dumps(meta,indent=2)+'\n',encoding='utf-8')
    print(key,ids,len(frames),'verified',movie.stat().st_size,flush=True)
if __name__=='__main__':
    if sys.argv[1:] not in (['--low'],['--high']):raise SystemExit('Use --low or --high')
    render(sys.argv[1]=='--high')
