"""Same projected reference section, camera, phase and displacement scale in both solvers."""
from lab import *
from panels import labeled,Image,Page,INK,MUTE,NEG,POS,TEAL,CASE,BODY,BG,WHITE,LINE,YELLOW,legend
from fem import build
from contact_audit import transfer
from drawing import PALETTE

def section(tag,fem=False):
    pts,el,ids,foot,meta=build(tag)
    offset=np.array([0.,meta['offset'],0.])
    section=abs(pts[el[:,:4],2]).max(axis=1)<.005
    quad=el[section][:,[0,1,3,2]]
    if fem:
        with np.load(OUT/'fem'/(tag+'.npz')) as f:
            cm=f['cm'][160::2,:2]
            pos=pts[None,:,:2]+.001*f['displacement'][160::2,:,:2]
    else:
        q=params(tag)
        d=track(tag)
        cm=d['cm'][160::2,:2]
        A=transfer(d['nodes'],pts-offset)
        disp=d['displacement'][80:,:,:2].astype(float)*.001
        pos=pts[None,:,:2]+np.stack([A@u for u in disp])
        pick=np.unique(el[ids==4])
        c,R,_=bay(SEEDS[tag.split('_')[0]],q['pose'])
        local=(pts[pick]-c-offset)@R
        rr=d['R'][160::2]
        pos[:,pick]=rr[:,None,0,:2]+np.einsum('ij,tkj->tik',local,rr[:,3:5])
    assert len(cm)==len(pos)==81
    return dict(pos=pos,cm=cm,quads=quad,kind=ids[section],J=(cm[-1,0]-cm[0,0])/4)

def panel(p,d,x,y,frame,title):
    origin=[x+77,y+212]
    def xy(v):return v*[9.2,-9.2]+origin
    u=xy(d['pos'][frame])
    p.text(x+20,y+24,title,18,INK,True)
    p.text(x+566,y+24,"J   %+.4f  mm/周期"%d['J'],16,TEAL if d['J']>0 else POS,True,'rm')
    for i in range(0,51,5):
        a=origin[0]+9.2*i
        p.line([(a,y+51),(a,y+216)],'#D9E6EC',.8)
    for idx,k in zip(d['quads'],d['kind']):
        p.poly(u[idx],PALETTE[k])
    p.line([(x+21,y+212),(x+566,y+212)],INK,1.5)
    cm=xy(d['cm'][frame])
    start=xy(d['cm'][0])
    p.line([(start[0],y+48),(start[0],y+58)],INK,1.3)
    p.line([(start[0],y+48),(cm[0],y+48)],TEAL,2.3)
    p.dot(cm[0],y+48,3.5,TEAL)
    p.dot(*cm,5.5,INK);p.dot(*cm,4,YELLOW)
    p.text(x+21,y+240,'相对 4T 的质心位移',14,MUTE)
    p.text(x+565,y+240,'%+.3f mm'%(d['cm'][frame,0]-d['cm'][0,0]),16,INK,True,'rm')

def save(filename,records,heading):
    frames=[]
    for t in range(81):
        p=labeled(1180,688,'同相位运动    /    形变与位移 × 1',heading,'t   =   %.2f T'%(4+t/20))
        for i,(title,d) in enumerate(records):
            panel(p,d,590*(i%2),94+(i//2)*267,t,title)
        p.line([(590,105),(590,614)],LINE)
        p.line([(16,360),(1164,360)],LINE)
        p.box(0,630,1180,58,BG)
        legend(p,23,659,[(BODY,'PVA'),(NEG,'负芯'),(POS,'正芯'),(CASE,'电子舱'),(YELLOW,'质心')])
        p.text(945,658,'参考中面投影   ·   固定相机   ·   慢放',15,MUTE,False,'rm')
        p.line([(985,658),(1077,658)],INK,3)
        p.text(1147,658,'10 mm',14,INK,True,'rm')
        im=p.final()
        if t==0:pal=im.quantize(colors=240,method=Image.Quantize.MEDIANCUT)
        frames.append(im.quantize(palette=pal,dither=Image.Dither.NONE))
    frames[0].save(OUT/filename,save_all=True,append_images=frames[1:],duration=[85]*80+[1100],loop=0,disposal=1,optimize=True)

if __name__=='__main__' and 'arms' in sys.argv:
    best=read(OUT/'selected.json')['best']
    rec=[(name+'    /    '+arm+('   整周期' if arm=='A' else '   时段加权'),section(best[name+arm]))
         for name in ('U0','H12p') for arm in ('A','B')]
    save('arms.gif',rec,'两起点的最佳可行结果   ·   自研标准网格')
elif __name__=='__main__':
    rec=[(('COMSOL' if k else '自研')+'    /    '+tag,section(tag,k)) for k in [False,True] for tag in ['U0_0','U0_3']]
    save('motion.gif',rec,'U0 初形与第三步   ·   两种三维求解')
