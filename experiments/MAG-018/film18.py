"""Fixed world top view of FE nodes (nm output). Rigid markers and edges both use Q1."""
from art18 import *
from mesh18 import grid
from native18 import JOB,INDEX
from workflow18 import solution
from PIL import Image,ImageDraw,ImageFont
from functools import lru_cache
from scipy.spatial import ConvexHull
import imageio_ffmpeg as ff
VID=BASE/'animation'
@lru_cache(None)
def font(k,bold=False):
    return ImageFont.truetype('C:/Windows/Fonts/msyh'+('bd' if bold else '')+'.ttc',k)
def nodes(n,ts):
    w=JOB/n
    raw=w/'motion.npz';f=VID/(n+'.npz')
    if f.exists():
        g=load(f);np.testing.assert_array_equal(g['t'],ts)
        return g
    g=load(w/'input.npz')
    with np.load(raw) as y:
        pack(f,x=g['x'],size=g['size'],step=g['step'],ids=g['ids'],battery=g['battery'],pcb=g['pcb'],
             t=ts,u=y['u'][ts],cm=y['cm'][ts],R=y['pcb'][ts])
    return load(f)
class Body:
    def __init__(self,n,ts):
        pose,a=solution(n)
        self.g=g=nodes(n,ts)
        self.pos=g['x']+g['u'].reshape(len(ts),3,-1).transpose(0,2,1)*1.e-6
        self.meshes=[]
        for field in a:
            tri=surface(field)
            xyz,inv=np.unique(np.round(tri.reshape(-1,3),8),axis=0,return_inverse=True)
            self.meshes.append((grid(g,xyz),inv.reshape(-1,3)))
        self.boxes=[grid(g,g[k]) for k in ['battery','pcb']]
    def limits(self):
        p=self.meshes[0][0]
        low=[];high=[]
        for x in self.pos:
            pt=(p@x)[:,[0,2]]
            low.append(pt.min(0));high.append(pt.max(0))
        return np.min(low,0),np.max(high,0)
    def draw(self,i,origin,scale,W,H):
        x0,z0=origin;z=self.pos[i]
        image=np.full((H,W,3),255,dtype='uint8')
        def pix(p):return np.c_[(p[:,0]-x0)*scale,(z0-p[:,2])*scale,p[:,1]*scale]
        image[:,np.flatnonzero(np.abs((np.arange(W)/scale+x0+5)%10-5)<.5/scale),:]=[232,237,241]
        image[np.flatnonzero(np.abs((z0-np.arange(H)/scale+5)%10-5)<.5/scale),:,:]=[232,237,241]
        for k,(G,t) in enumerate(self.meshes):
            points=pix(G@z);a=points[t]
            s,mask=raster(a,np.zeros(len(a)),W,H)
            color=np.array(mc.to_rgb(['#a5c3d1',BODY[1],BODY[2]][k]))*255
            image[mask]=np.clip(color*(.83+.2*s[mask,1,None]),0,255)
            image[mask & ~nd.binary_erosion(mask)]=np.uint8(color*.62)
        im=Image.fromarray(image);d=ImageDraw.Draw(im)
        for g,c in zip(self.boxes,['#8e66ab','#2f5e8a']):
            pts=pix(g@z)[:,:2];d.polygon(list(map(tuple,pts[ConvexHull(pts).vertices])),fill=c,outline=INK,width=1)
        trail=pix(self.g['cm'][:i+1])[:,:2]
        if i:d.line(list(map(tuple,trail)),fill='#bd2449',width=4)
        start=trail[-1]
        end=start+10*scale*self.g['R'][i,[0,2],0]*[1,-1]
        v=unit2(end-start);side=np.array([v[1],-v[0]])
        d.line([tuple(start),tuple(end)],fill=INK,width=4)
        d.polygon(list(map(tuple,[end,end-13*v+6*side,end-13*v-6*side])),fill=INK)
        d.ellipse((*tuple(start-5),*tuple(start+5)),fill='#bd2449',outline='white',width=1)
        return im
def unit2(v):return v/max(np.linalg.norm(v),1.e-8)
def animate(names,tag,title,field=False):
    VID.mkdir(exist_ok=True)
    jf=VID/(tag+'.json')
    if (VID/(tag+'.mp4')).exists() and jf.exists():
        spec=read(jf)
        if (spec['cases']==names and spec['video_sha']==sha(VID/(tag+'.mp4')) and
            spec['traces']==[sha(OUT/'traces'/(n+'.csv')) for n in names] and
            spec['data']==[sha(VID/(n+'.npz')) for n in names]):return
    specs=[read(INDEX/(n+'.json'))['spec'] for n in names]
    T=specs[0]['rig']['T'];end=specs[0]['end_ms']
    assert all(x['end_ms']==end and x['level']==specs[0]['level'] for x in specs)
    dim={'offset':'z','axis':'x'}.get(field,'h')
    for x in specs:
        if field=='working':
            assert dict(x['rig'],h=0,z=0)==dict(specs[0]['rig'],h=0,z=0) and x['hashes']==specs[0]['hashes']
        elif field:
            assert {**x['rig'],dim:0}=={**specs[0]['rig'],dim:0} and x['hashes']==specs[0]['hashes']
        else:
            assert x['rig']==specs[0]['rig'] and x['pose']==specs[0]['pose']
    keys=[f"球心距地 {s['rig']['h']} mm" for s in specs] if field else ['共同初形','A · 纵向目标','B · 横向目标']
    if field=='offset':keys=[f"球心 Z  {s['rig']['z']:+g} mm" for s in specs]
    if field=='axis':keys=[f"球心 X  {s['rig']['x']:g} mm" for s in specs]
    if field=='working':keys=[f"h {s['rig']['h']}   Z {s['rig']['z']:+g} mm" for s in specs]
    colors=[BLUE,RED] if len(names)==2 else ([INK,BLUE,RED] if field else [INK,BLUE,TEAL])
    assert 2<=len(names)<=3
    dims=(1600,1008 if len(names)==3 else 720)
    ts=np.arange(2*T,end+1,6)
    assert ts[-1]==end
    views=[Body(n,ts) for n in names]
    limits=np.array([v.limits() for v in views]);mn=limits[:,0,:].min(0)-2;mx=limits[:,1,:].max(0)+2
    W,H=960,272
    scale=min(W/(mx[0]-mn[0]),H/(mx[1]-mn[1]))
    center=(mn+mx)/2;orig=center+[-W,H]/(2*scale)
    tracks=[np.genfromtxt(OUT/'traces'/(n+'.csv'),names=True,delimiter=',') for n in names]
    win=np.concatenate([np.c_[q['X'][2*T:]-q['X'][2*T],q['Z'][2*T:]-q['Z'][2*T]] for q in tracks])
    e=max(abs(win).max()*1.14,.15);fps=15 if end//T==4 else 24
    movie=TMP/(tag+'_build.mp4')
    encoder=ff.write_frames(str(movie),dims,fps=fps,codec='libx264',quality=8,macro_block_size=1,output_params=['-movflags','+faststart'])
    encoder.send(None)
    try:
        for j,t in enumerate(ts):
            im=Image.new('RGB',dims,'white')
            d=ImageDraw.Draw(im)
            def txt(x,y,s,k=20,col=INK,bold=False,anchor='lm'):d.text((x,y),s,font=font(k,bold),fill=col,anchor=anchor)
            txt(36,39,title,31,INK,True)
            txt(36,85,'固定俯视    +X 向右    +Z 向上     网格 10 mm    深色箭头为 PCB 朝向    红点为全质量质心',19,NOTE)
            txt(1550,39,f'驱动  {t-2*T:03d} ms    /    {(t-2*T)/T:.2f} 周期',24,TEAL,True,'rm')
            txt(1373,86,'相对起点的质心轨迹',19,NOTE,False,'mm')
            for k,(v,n,q) in enumerate(zip(views,names,tracks)):
                y0=116+294*k
                d.line([(36,y0-6),(1560,y0-6)],fill=GRID,width=2)
                txt(36,y0+36,keys[k],20,colors[k],True)
                txt(36,y0+76,n,17,NOTE)
                im.paste(v.draw(j,orig,scale,W,H),(218,y0))
                for h,key in enumerate(['X','Z','yaw']):
                    val=q[key][t]-(q[key][2*T] if key!='yaw' else 0)
                    txt(36,y0+130+h*42,(['ΔX','ΔZ','偏航'][h])+f'   {val:+.3f}'+(' mm' if key!='yaw' else '°'),18)
                ctr=np.array([1374.,y0+125.])
                for h in range(2):
                    u=np.eye(2)[h]*113;d.line([tuple(ctr-u),tuple(ctr+u)],fill='#a3bdc8',width=2)
                path=ctr+(np.c_[q['X'][2*T:t+1],q['Z'][2*T:t+1]]-[q['X'][2*T],q['Z'][2*T]])*[110/e,-110/e]
                if j:d.line(list(map(tuple,path)),fill=colors[k],width=3)
                u=path[-1];d.ellipse((*tuple(u-5),*tuple(u+5)),fill='#bd2449')
                txt(1374,y0+255,f'两轴范围 ±{e:.2f} mm',15,NOTE,False,'mm')
            encoder.send(np.asarray(im))
    finally:encoder.close()
    assert movie.stat().st_size>10000
    assert ff.count_frames_and_secs(str(movie))[0]==len(ts)
    movie.replace(VID/(tag+'.mp4'))
    put(VID/(tag+'.json'),dict(cases=names,fps=fps,ms=ts,extents=[mn,mx],mm_per_px=1/scale,
        traces=[sha(OUT/'traces'/(n+'.csv')) for n in names],
        video_sha=sha(VID/(tag+'.mp4')),data=[sha(VID/(n+'.npz')) for n in names]))
if __name__=='__main__':
    if all((OUT/'metrics'/(n+'.json')).exists() and read(OUT/'metrics'/(n+'.json'))['solved'] for n in ['L15','W01','W02']):
        animate(['L15','W01','W02'],'height_offset','球心高度和偏置如何改变步长    /    019 A 同形、同周期','working')
    if all((OUT/'metrics'/(n+'.json')).exists() and read(OUT/'metrics'/(n+'.json'))['solved'] for n in ['L08','L09']):
        animate(['L08','L09'],'offset_pair','同一初形，磁铁偏置相反    /    横移方向改变，两组均向后退','offset')
    animate(['L02','L01'],'field_pair','同一初形，改变球心高度    /    两组均超过冲击筛选线',True)
    if all((OUT/'metrics'/(n+'.json')).exists() and read(OUT/'metrics'/(n+'.json'))['solved'] for n in ['L00','L01','L02']):
        animate(['L00','L02','L01'],'field_heights','同一构型，球心距地 95、75 和 65 mm    /    后两组冲击超限',True)
