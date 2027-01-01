"""Side section, K1/HC, from the original simulated material points at Y=0.
Supply MAG-020 directory and the HC directory containing the native outputs.
Requires numpy, scipy, contourpy, Pillow. No physics solver is invoked.
"""
from pathlib import Path
import sys, hashlib, json, itertools, math
import numpy as np
from PIL import Image, ImageFont, ImageDraw
from scipy.sparse import csr_matrix
import contourpy
root=Path(__file__).resolve().parents[1]
def read(f):return json.loads(f.read_text(encoding='utf8'))
def sha(f):return hashlib.sha256(f.read_bytes()).hexdigest()
def mapping(points,g):
    # Q1 basis in original (X,height,right) order
    size=g['size'];h=g['step']
    a=(points-[-1,-1,-13])/h
    i=np.floor(a).astype(int)
    ids=np.full(np.prod(size+1),-1);ids[g['ids']]=np.arange(len(g['ids']))
    corners=np.array(list(itertools.product([0,1],repeat=3)))
    ar=ids[np.ravel_multi_index((i[:,None]+corners).transpose(2,0,1),size+1)]
    w=np.where(corners[None],(a-i)[:,None],1-(a-i)[:,None]).prod(2)
    assert not np.any((ar<0)&(w>1e-8))
    W=csr_matrix((w.ravel(),ar.clip(0).ravel(),np.arange(len(points)+1)*8),shape=(len(points),len(g['ids'])))
    np.testing.assert_allclose(W@g['x'],points+[0,1.2,0],rtol=0,atol=1.e-7)
    return W

def load(archive,raw):
    g=dict(np.load(raw/'input.npz',allow_pickle=False))
    results=archive/'results'
    met=read(results/'metrics/HC.json')
    native=read(results/'native/HC.json')
    assert native['spec']['root']=='K1' and met['rig']['h']==79 and met['rig']['T']==120
    assert sha(raw/'batch.log')==met['timing']['log_sha']
    assert sha(raw/'input.npz')==native['mesh_sha']
    m=np.load(raw/'motion.npz',allow_pickle=False)
    cm=m['cm']
    take=np.arange(0,961,10)
    u=m['u'][take]
    assert u.dtype==np.int32
    n=0
    with (raw/'batch.log').open('rb') as log:
        for l in log:
            if not l.startswith(b'M17 NODE '):continue
            key,vals=l[9:].split(None,1)
            if n<len(take) and int(key)==take[n]:
                np.testing.assert_array_equal(np.fromstring(vals,sep=' '),u[n])
                n+=1
    assert n==len(take)
    pos=g['x']+u.reshape(len(take),3,-1).transpose(0,2,1)*1.e-6
    np.testing.assert_allclose((g['mass']/g['mass'].sum())@pos,cm[take],rtol=0,atol=1.e-6)
    t=np.genfromtxt(results/'traces/HC.csv',names=True,delimiter=',')
    np.testing.assert_allclose(cm,np.stack([t[k] for k in 'XYZ'],axis=1),rtol=0,atol=1.e-8)
    fields=np.load(results/'design/K1.npz',allow_pickle=False)['a']
    assert [hashlib.sha256(np.ascontiguousarray(f).tobytes()).hexdigest() for f in fields]==native['spec']['hashes']
    lines=[]
    for s in fields:
        rings=contourpy.contour_generator(x=np.arange(-1,101.1,.5),y=np.arange(-1,19.1,.5),z=s[:,:,26].T).lines(0)
        assert len(rings)==1
        lines.append(rings[0])
    for x,z,w,h in [(40,5,18,4),(56,5.8,10,2.5)]:
        lines.append(np.array([[x-w/2,z-h/2],[x+w/2,z-h/2],[x+w/2,z+h/2],[x-w/2,z+h/2],[x-w/2,z-h/2]]))
    mapped=[]
    for line in lines:
        path=np.concatenate([np.linspace(a,b,1+int(np.linalg.norm(b-a)/.2),endpoint=False) for a,b in zip(line[:-1],line[1:])])
        W=mapping(np.c_[path,np.zeros(len(path))],g)
        mapped.append(np.array([W@v[:,:2] for v in pos]))
    np.savez_compressed(root/'section.npz',time_ms=take,cm_XZ_mm=cm[:,:2],
        **dict(zip(['body','rear','front','pcb','battery'],mapped)))
    manifest=dict(log_sha256=met['timing']['log_sha'],mesh_sha256=native['mesh_sha'],source_field_hashes=native['spec']['hashes'],
                  frames=n,section_snapshot=sha(root/'section.npz'),cm_gain_pre_mm=cm[240,0]-cm[0,0],cm_gain_run_mm=cm[-1,0]-cm[240,0])
    (root/'section-source.json').write_text(json.dumps(manifest,indent=2)+'\n',encoding='utf8')
    print(manifest)

def draw():
    data=np.load(root/'section.npz')
    assert sha(root/'section.npz')==read(root/'section-source.json')['section_snapshot']
    take=data['time_ms'];cm=data['cm_XZ_mm']
    keys=['body','rear','front','pcb','battery']
    curves=[data[k] for k in keys]
    colors=['#c3dce4','#148379','#db8628','#345b9e','#8a62ab']
    ink='#17354b';muted='#486173';gray='#d3e2e8';green='#097768';brown='#a95b15'
    ss=2;width=948;height=608
    fonts={}
    def text(x,y,msg,n=17,c=ink,b=False,a='lm'):
        if (n,b) not in fonts:fonts[n,b]=ImageFont.truetype('C:/Windows/Fonts/msyh'+('bd' if b else '')+'.ttc',ss*n)
        dr.text((ss*x,ss*y),msg,anchor=a,font=fonts[n,b],fill=c)
    def line(x,y,x1,y1,c=gray,lw=1):
        dr.line((ss*x,ss*y,ss*x1,ss*y1),fill=c,width=ss*lw)
    def dot(x,y,c,r=4):dr.ellipse(((x-r)*ss,(y-r)*ss,(x+r)*ss,(y+r)*ss),fill=c)
    def phase_arrow(x,y,phi):
        a,b=-np.sin(phi),-np.cos(phi)
        dr.ellipse(((x-18)*ss,(y-18)*ss,(x+18)*ss,(y+18)*ss),outline=ink,width=ss*2)
        line(x-12*a,y-12*b,x+13*a,y+13*b,ink,3)
        for k in [-1,1]:
            line(x+13*a,y+13*b,x+5*a-6*k*b,y+5*b+6*k*a,ink,3)
    xx=lambda x:50+x*6.55
    zz=lambda z:363-z*6.55
    tx=lambda t:75+t*.86
    ty=lambda dx:526-2.4*dx
    frames=[]
    for i,t in enumerate(take):
        im=Image.new('RGB',(ss*width,ss*height),'white');dr=ImageDraw.Draw(im)
        text(28,28,'K1   磁体静置与起转后的质心位移',23,ink,True)
        text(917,28,'COMSOL  ·  HC  /  10 倍慢放',16,muted,False,'rm')
        text(28,64,'球心 (50, 0, −79) mm     120 ms/圈     纵剖面  +X 向右，+Z 向上',16,muted)
        phase_arrow(891,72,max(0,t-240)*math.pi/60)
        text(858,72,'球磁矩',15,muted,False,'rm')
        line(28,100,920,100)
        text(29,124,('静态预加载' if t<240 else '磁源旋转')+'    '+f'{t-240:+d} ms',18,brown if t<240 else green,True)
        text(916,124,('从初始摆放算起' if t<240 else '从起转时刻算起')+f'    质心 ΔX = {cm[t,0]-cm[0 if t<240 else 240,0]:+.2f} mm',18,ink,True,'rm')
        for x in range(0,121,10):
            line(xx(x),153,xx(x),363,'#e7eef0')
            line(xx(x),363,xx(x),368,muted)
            text(xx(x),383,str(x),14,muted,False,'mm')
        text(924,383,'mm',14,muted,False,'rm')
        for n in range(154,364,8):line(xx(50),n,xx(50),n+4,brown,2)
        text(xx(50),157,'球心投影',14,brown,False,'mm')
        for j,a in enumerate(curves):
            pts=[(int(ss*xx(x)),int(ss*zz(z))) for x,z in a[i]]
            assert min(q[1] for q in pts)>ss*162 and max(q[0] for q in pts)<ss*922
            dr.polygon(pts,fill=colors[j],outline='#779baa' if j==0 else colors[j],width=2)
        dot(xx(cm[t,0]),zz(cm[t,1]),'white',6)
        dot(xx(cm[t,0]),zz(cm[t,1]),ink,3.5)
        line(26,363,920,363,muted,2)
        for x,j,k in [(40,1,'后芯'),(144,3,'板'),(230,4,'电池'),(329,2,'前芯')]:
            dot(x,409,colors[j],6);text(x+14,409,k,15)
        dot(438,409,ink,4);text(451,409,'质心投影',15)
        text(918,409,'初态足底离地 1.85 mm，实物起放条件需记录',15,muted,False,'rm')
        dr.rectangle((tx(0)*ss,439*ss,tx(240)*ss,533*ss),fill='#fdf3e9')
        dr.rectangle((tx(240)*ss,439*ss,tx(960)*ss,533*ss),fill='#ebf5f3')
        for dx in [0,15,30]:
            text(61,ty(dx),str(dx),14,muted,False,'rm')
            line(tx(0),ty(dx),tx(960),ty(dx),'#cedee0')
        for tt in [0,240,360,480,600,720,840,960]:
            line(tx(tt),439,tx(tt),533,'#bdd3d6')
            text(tx(tt),550,str(tt-240),14,muted,False,'mm')
        text(18,452,'mm',12,muted)
        text(933,550,'ms',12,muted,False,'rm')
        if t>=240:
            text(179,462,f'预载  +{cm[240,0]-cm[0,0]:.2f} mm',16,brown,True,'mm')
        for start,end,col in [(0,min(t,240),brown),(240,t,green)]:
            if end>start:dr.line([(ss*tx(j),ss*ty(cm[j,0]-cm[0,0])) for j in range(start,end+1)],fill=col,width=3*ss)
        dot(tx(t),ty(cm[t,0]-cm[0,0]),ink,4)
        text(28,583,'曲线为相对摆放时的累计质心位移。0 ms 起转。剖面用真实仿真节点插值，固定相机，未放大。',15,muted)
        frames.append(im.resize((width,height),Image.Resampling.LANCZOS).quantize(128,method=Image.Quantize.MEDIANCUT,dither=Image.Dither.NONE))
    frames[0].save(root/'K1-start.gif',save_all=True,append_images=frames[1:],duration=[100]*(len(frames)-1)+[1600],loop=0,disposal=1,optimize=False)
    print('verified',len(frames),'frames',cm[240,0]-cm[0,0],cm[-1,0]-cm[240,0])
if __name__=='__main__':
    if len(sys.argv)==3:load(Path(sys.argv[1]),Path(sys.argv[2]))
    draw()
