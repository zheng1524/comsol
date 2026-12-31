"""Synchronous fixed XY/XZ orthographic views of the COMSOL mesh. Z up."""
from film18 import Body,VID,Image,ImageDraw,font,ConvexHull,ff,unit2
from evidence18 import *
from functools import lru_cache

BERRY='#b4254b'
def xy(p):return p[..., [0,2]]*[1.,-1.]
def xz(p):return p[..., [0,1]]
def px(points):return list(map(tuple,points))
def arrow(d,a,v,length=12,col=INK):
    a=np.asarray(a)
    e=a+v
    w=unit2(v)*length
    n=np.array([w[1],-w[0]])*.48
    d.line(px([a,e]),fill=col,width=4)
    d.polygon(px([e,e-w+n,e-w-n]),fill=col)
def dot(d,u,r=6,c=BERRY):
    d.ellipse((*tuple(u-r),*tuple(u+r)),fill=c,outline='white',width=2)
def txt(d,x,y,s,k=20,col=INK,bold=False,anchor='lm'):
    d.text((x,y),s,font=font(k,bold),fill=col,anchor=anchor)

@lru_cache(None)
def background(x1,x2,y1,y2,scale,ground):
    im=Image.new('RGB',((x2-x1)*scale,(y2-y1)*scale),'#f6f9fb')
    d=ImageDraw.Draw(im)
    for x in range(x1,x2):
        u=(x-x1)*scale
        if x%10==0:d.line((u,0,u,im.height),fill='#dee8ee')
    for y in range(y1,y2):
        v=(y2-y)*scale
        if y%10==0:d.line((0,v,im.width,v),fill='#dee8ee')
    if ground:
        d.rectangle((0,y2*scale,im.width,im.height),fill='#e2e8ea')
        d.line((0,y2*scale,im.width,y2*scale),fill=NOTE,width=2)
    return np.asarray(im)

def body_view(b,i,proj,bounds,scale):
    x1,x2,y1,y2=bounds
    buf=background(*bounds,scale,proj is xz).copy()
    H,W=buf.shape[:2]
    def pix(p):return (proj(p)-[x1,y2])*[scale,-scale]
    def depth(p):return p[:,1 if proj is xy else 2]*scale
    v=b.pos[i]
    for k,(G,faces) in enumerate(b.meshes):
        xyz=G@v
        uv=pix(xyz)
        if k==0:assert (uv.min(0)>0).all() and (uv.max(0)<[W,H]).all(), (i,uv.min(0),uv.max(0))
        a=np.c_[uv,depth(xyz)][faces]
        s,mask=raster(a,np.zeros(len(a)),W,H)
        color=np.array(mc.to_rgb(BODY[k]))*255
        buf[mask]=np.clip(color*(.83+.2*s[mask,1,None]),0,255)
        buf[mask & ~nd.binary_erosion(mask)]=np.uint8(color*.62)
    im=Image.fromarray(buf); d=ImageDraw.Draw(im)
    for g,c in zip(b.boxes,['#8e66ab','#2f5e8a']):
        u=pix(g@v); d.polygon(px(u[ConvexHull(u).vertices]),fill=c,outline=INK,width=1)
    u=pix(b.g['cm'][:i+1])
    if i:d.line(px(u),fill=BERRY,width=3)
    arrow(d,u[-1],proj(b.g['R'][i,:,0])*[1,-1]*12*scale)
    dot(d,u[-1],7)
    return im

def place(im,b,i,x0,y0,proj,bounds,scale):
    d=ImageDraw.Draw(im)
    im.paste(body_view(b,i,proj,bounds,scale),(x0,y0))
    x1,x2,y1,y2=bounds
    for x in range(x1,x2):
        if x%20==0:txt(d,x0+(x-x1)*scale,y0+(y2-y1)*scale+18,str(x),16,NOTE,False,'mm')
    for y in range(y1,y2):
        if y%10==0:txt(d,x0-10,y0+(y2-y)*scale,str(y),16,NOTE,False,'rm')
    txt(d,x0+(x2-x1)*scale-4,y0+(y2-y1)*scale+18,'+X →',17,INK,True,'rm')

def inset(d,win,psi,origin,box,s,step,col,mini=False):
    x0,y0=origin; x1,x2,y1,y2=box
    uv=lambda x,y:np.array([x0+(x-x1)*s,y0+(y2-y)*s])
    for x in np.arange(0,x2,step):
        if x<x1:continue
        d.line(px([uv(x,y1),uv(x,y2)]),fill=GRID,width=1 if x else 2)
        txt(d,*tuple(uv(x,y1)+[0,14]),f'{x:g}',17,NOTE,False,'mm')
    for y in np.arange(0,y2,step):
        if y<y1:continue
        d.line(px([uv(x1,y),uv(x2,y)]),fill=GRID,width=1 if y else 2)
        txt(d,*tuple(uv(x1,y)-[8,0]),f'{y:g}',17,NOTE,False,'rm')
    pts=uv(*win.T).T
    if len(pts)>1:d.line(px(pts),fill=col,width=4)
    for c in pts[::180]:dot(d,c,6,col)
    a=np.deg2rad(psi)
    arrow(d,pts[-1],np.array([np.cos(a),-np.sin(a)])*(44 if mini else 58))
    dot(d,pts[-1],8,BERRY)
    txt(d,*tuple(uv(x2,y1)+[14 if mini else 0,17]),'+X →',17,INK,True,'rm')
    txt(d,*tuple(uv(x1,y2)+[-8,-9]),'+Y ↑',17,INK,True,'rm')

def encode(names,stem,draw,dims,fps):
    VID.mkdir(exist_ok=True)
    tracks=[paths(n)[360:] for n in names]
    ts=tracks[0]['ms'].astype(int)[::6]
    views=[Body(n,ts) for n in names]
    for n,b,t in zip(names,views,tracks):
        spec=read(OUT/'native'/(n+'.json'))['spec']
        assert spec['rig']==read(OUT/'lock.json')['rig'] and ts[-1]==spec['end_ms']
        np.testing.assert_allclose(b.g['cm'],np.stack([t[k][::6] for k in 'XYZ'],1),atol=1e-8)
        r=b.g['R'][:,:,0]
        np.testing.assert_allclose(np.rad2deg(np.arctan2(-r[:,2],r[:,0])),-t['yaw'][::6],atol=1e-6)
    movie=TMP/(stem+'_build.mp4')
    enc=ff.write_frames(str(movie),dims,fps=fps,codec='libx264',quality=8,macro_block_size=1,
        output_params=['-threads','2','-movflags','+faststart'])
    enc.send(None)
    try:
        for i,ms in enumerate(ts):
            im=Image.new('RGB',dims,'white')
            draw(im,views,tracks,i,ms-360,names)
            if i in (0,len(ts)-1):im.save(TMP/(stem+'_'+str(i)+'.png'))
            if i%30==0:print(stem,i,flush=True)
            enc.send(np.asarray(im))
    finally:enc.close()
    assert ff.count_frames_and_secs(str(movie))[0]==len(ts)
    movie.replace(VID/(stem+'.mp4'))
    put(VID/(stem+'.json'),dict(cases=names,fps=fps,ms=ts,xyz=['X','-Z','Y'],raw_npz='solver axes',
        traces=[sha(OUT/'traces'/(n+'.csv')) for n in names],video_sha=sha(VID/(stem+'.mp4')),
        data=[sha(VID/(n+'.npz')) for n in names],script=sha(Path(__file__))))

def high(im,views,tracks,i,k,names):
    d=ImageDraw.Draw(im)
    b,t=views[0],tracks[0]
    txt(d,45,42,'共同初形   /   机头右转，质心向左移',33,INK,True)
    txt(d,1622,42,f'V01    ·    COMSOL  原网格       {k:4} ms    /    {k/180:.2f} 周期',23,TEAL,True,'rm')
    d.line((44,81,1630,81),fill=GRID,width=2)
    txt(d,76,114,'俯视   XY     +Y 向左侧，+X 为初始前进方向',22,INK,True)
    place(im,b,i,76,144,xy,(0,112,-28,48),8)
    txt(d,76,813,'侧视   XZ     +Z 向上，地面 Z = 0',22,INK,True)
    place(im,b,i,76,838,xz,(0,112,-3,22),8)
    txt(d,1060,114,'质心轨迹局部放大   /   俯视',22,INK,True)
    win=np.c_[t['X']-t['X'][0],t['Z'][0]-t['Z']][:k+1]
    psi=-t['yaw'][k]
    inset(d,win,psi,(1100,170),(-2,8,-.5,10),50,2,TEAL)
    txt(d,1055,765,f'ΔX   {win[-1,0]:+.2f} mm       ΔY   {win[-1,1]:+.2f} mm',24,TEAL,True)
    txt(d,1055,813,f'质心高度   {t["Y"][k]:.2f} mm       偏航   {psi:+.1f}°',22,INK,True)
    d.line((1055,854,1628,854),fill=GRID,width=2)
    txt(d,1055,894,'深色箭头为机头朝向，红点为质心。',20,NOTE)
    txt(d,1055,934,'左图网格 10 mm，右图网格 2 mm。',20,NOTE)
    txt(d,1055,974,'磁芯、PCB 和电池以透视方式叠加显示。',20,NOTE)
    txt(d,1055,1014,'已扣除 360 ms 预加载，播放时间放慢约 11 倍。',19,NOTE)

def branches(im,views,tracks,i,k,names):
    d=ImageDraw.Draw(im)
    txt(d,45,45,'双分支   /   同一磁场下的两周期对照',32,INK,True)
    txt(d,1622,45,f'COMSOL  粗网格       {k:3} ms    /    {k/180:.2f} 周期',23,TEAL,True,'rm')
    txt(d,45,94,'俯视 XY     +X 向前，+Y 向左，+Z 朝向读者。左侧为固定世界坐标，右侧放大各自从起转时刻算起的质心位移。',21,NOTE)
    for j,(b,t,n,c) in enumerate(zip(views,tracks,names,[NOTE,BLUE,TEAL])):
        y=129+j*298
        d.line((44,y,1630,y),fill=GRID,width=2)
        txt(d,48,y+54,['共同初形','A  纵向目标','B  横向目标'][j],22,c,True)
        txt(d,48,y+96,n,20,NOTE)
        place(im,b,i,241,y+25,xy,(0,112,-15,15),8)
        win=np.c_[t['X']-t['X'][0],t['Z'][0]-t['Z']][:k+1]
        psi=-t['yaw'][k]
        inset(d,win,psi,(1225,y+49),(-.25,2.32,-.26,1.02),148,.5,c,True)
        txt(d,48,y+148,f'ΔX   {win[-1,0]:+.3f}',19,INK)
        txt(d,48,y+187,f'ΔY   {win[-1,1]:+.3f}',19,INK)
        txt(d,48,y+226,f'偏航  {psi:+.2f}°',19,INK)
    txt(d,45,1053,'单位 mm    /    深色箭头表示机头朝向，红点表示质心。已扣除 360 ms 预加载。短程对照不能判断长期稳定性。',19,NOTE)

if __name__=='__main__':
    if len(sys.argv)==1:encode(['V01'],'zup_V01',high,(1680,1080),15)
    else:encode(['C07',*sys.argv[1:]],'zup_branches',branches,(1680,1080),8)
