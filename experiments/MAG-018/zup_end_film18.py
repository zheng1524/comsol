"""Six-cycle synchronized XY and XZ views of three archived COMSOL solutions."""
from concurrent.futures import ProcessPoolExecutor
from zup_film18 import (Body,VID,Image,ImageDraw,place,inset,xy,xz,txt,ff,TEAL,BLUE,NOTE,INK,GRID)
from zup18 import audit,BASE,OUT,TMP,put,sha,Path,np
import subprocess

CASES=['V01','HA','HB']
C=['#556b80',BLUE,'#b54b24']
LABEL=['共同初形','A    纵向目标','B    横向目标']
SUB=['V01    ·    019 A','HA    ·    A01d','HB    ·    B03']
STEM='zup_endpoints_H'
FRAMES=np.arange(360,1441,6)
TOP=(0,112,-28,62)
SIDE=(0,112,-4,26)
FPS=15
def folder(n):
    src=[VID/(n+'.npz'),OUT/'traces'/(n+'.csv'),BASE/'zup_film18.py',BASE/'film18.py',BASE/'art18.py',Path(__file__)]
    d=TMP/('six_'+n+'_'+''.join(sha(p)[:5] for p in src));d.mkdir(exist_ok=True)
    return d

def bodies(n):
    p=audit(n);b=Body(n,FRAMES)
    np.testing.assert_allclose(b.g['cm'],np.stack([p.t[k][::6] for k in 'XYZ'],1),atol=1.e-8)
    r=b.g['R'][:,:,0]
    np.testing.assert_allclose(np.rad2deg(np.arctan2(-r[:,2],r[:,0])),p.psi[::6],atol=1.e-6)
    where=folder(n)
    for i in range(len(FRAMES)):
        target=where/f'{i:03}.png'
        if target.exists():continue
        im=Image.new('RGB',(624,730),'white')
        place(im,b,i,45,0,xy,TOP,5)
        place(im,b,i,45,536,xz,SIDE,5)
        # Show the forward direction once above each panel, away from the 100 mm tick.
        d=ImageDraw.Draw(im)
        for y in (468,704):
            d.rectangle((510,y-15,612,y+15),fill='white')
            txt(d,545,y,'100',16,NOTE,False,'mm')
        temp=target.with_suffix('.part')
        im.save(temp,format='PNG',compress_level=2)
        temp.replace(target)
        if i%60==0:print(n,i,flush=True)
    return str(where)

def draw(q,dirs,i):
    ms=i*6
    im=Image.new('RGB',(1920,1240),'white')
    d=ImageDraw.Draw(im)
    txt(d,38,41,'同一驱动下的六周期运动',34,INK,True)
    txt(d,554,44,'COMSOL    /    32 × 6 × 8    /    固定世界坐标',22,NOTE)
    txt(d,1882,41,f'{ms:4} ms       {ms/180:.2f} / 6 周期',27,TEAL,True,'rm')
    d.line((38,84,1882,84),fill=GRID,width=5)
    d.line((38,84,38+1844*ms/1080,84),fill=TEAL,width=5)
    for k in range(7):
        x=38+1844*k/6
        d.ellipse((x-5,79,x+5,89),fill=TEAL if ms>=k*180 else GRID)
    for j,p in enumerate(q):
        x0=18+628*j
        if j:d.line((x0-3,107,x0-3,1176),fill=GRID,width=2)
        txt(d,x0+42,124,LABEL[j],28,C[j],True)
        txt(d,x0+605,124,SUB[j],21,C[j],True,'rm')
        with Image.open(dirs[j]/f'{i:03}.png') as part:im.paste(part,(x0,184))
        txt(d,x0+45,162,'俯视   XY      +Y ↑  左移',19,INK,True)
        txt(d,x0+604,162,'+X →  前进',19,NOTE,False,'rm')
        txt(d,x0+45,697,'侧视   XZ      +Z ↑  高度',19,INK,True)
        txt(d,x0+604,697,'地面 Z = 0',19,NOTE,False,'rm')
        txt(d,x0+92,917,'质心轨迹局部放大   /   XY',20,C[j],True)
        win=np.c_[p.x,p.y][:ms+1]
        inset(d,win,p.psi[ms],(x0+76,949),(-2,19.8,-2,14),13.1,4,C[j],True)
        for k,(key,val) in enumerate([('ΔX',f'{p.x[ms]:+.2f}'),('ΔY',f'{p.y[ms]:+.2f}'),
                    ('高度 Z',f'{p.z[ms]:.2f}'),('偏航变化',f'{p.psi[ms]-p.psi[0]:+.1f}°')]):
            y=963+55*k
            txt(d,x0+390,y,key,20,NOTE)
            txt(d,x0+596,y,val,23,C[j] if k<2 else INK,True,'rm')
    d.line((38,1191,1882,1191),fill=GRID,width=2)
    txt(d,38,1214,'深色箭头表示机头朝向，红点表示质心。磁芯和刚性部件叠加显示。各自从起转时刻计位移，已扣除 360 ms 预加载。',19,NOTE)
    txt(d,1882,1214,'单位 mm     /     播放放慢约 11 倍',19,NOTE,True,'rm')
    return im

def main():
    q=[audit(n) for n in CASES]
    with ProcessPoolExecutor(max_workers=3) as pool:
        dirs=list(map(Path,pool.map(bodies,CASES)))
    target=VID/(STEM+'.mp4')
    temp=TMP/(STEM+'_build.mp4')
    enc=ff.write_frames(str(temp),(1920,1240),fps=FPS,codec='libx264',quality=8,macro_block_size=1,
            output_params=['-threads','4','-movflags','+faststart'])
    enc.send(None)
    try:
        for i in range(len(FRAMES)):
            im=draw(q,dirs,i)
            if i in (0,90,150,180): im.save(TMP/(STEM+f'_{i}.png'))
            enc.send(np.asarray(im))
    finally:enc.close()
    assert ff.count_frames_and_secs(str(temp))[0]==181
    temp.replace(target)
    preview=target.with_suffix('.gif')
    temp=TMP/(STEM+'_preview.gif')
    flt=(r"select=not(mod(n\,2)),scale=1200:-1:flags=lanczos,split[a][b];"
         "[a]palettegen=max_colors=160[p];[b][p]paletteuse=dither=none:diff_mode=rectangle")
    subprocess.run([ff.get_ffmpeg_exe(),'-loglevel','error','-y','-i',str(target),'-filter_complex',flt,
                    '-fps_mode','vfr','-loop','0','-final_delay','110',str(temp)],check=True)
    with Image.open(temp) as g:assert g.n_frames==91 and g.size==(1200,775)
    temp.replace(preview)
    put(target.with_suffix('.json'),dict(cases=CASES,fps=FPS,ms=FRAMES,xyz=['X','-Z','Y'],raw_npz='solver axes',
        preview_sha=sha(preview),preview_stride=2,
        views_mm=dict(XY=TOP,XZ=SIDE),mm_per_px=.2,video_sha=sha(target),
        traces=[sha(OUT/'traces'/(n+'.csv')) for n in CASES],data=[sha(VID/(n+'.npz')) for n in CASES]))
    print('complete',target,flush=True)

if __name__=='__main__':main()
