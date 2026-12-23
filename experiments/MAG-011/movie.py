"""Deformed mid-sections from the actual solver states, never interpolation of scores."""
from fig import *
from measure import transfer

def pieces(d,local):
    fs=fields_of(d);c=np.array(d['spec']['bay'])
    # Subdivide reference material strips. Use 0.5 mm high strips and <=2.5 mm spans.
    xy=grid([X[:-1]+H/2,Y[:-1]+H/2])
    p=np.c_[xy,np.zeros(len(xy))]
    labels=(interp(fs[0],p)>0).astype(int)
    for i,f in enumerate(fs[1:]):labels[interp(f,p)>0]=i+2
    box,port=case_mask(p,c)
    labels[box|port]=0
    labels=labels.reshape(len(X)-1,len(Y)-1)
    pts=[];kind=[]
    for j,y in enumerate(Y[:-1]):
        i=0
        while i<len(X)-1:
            r=labels[i,j]
            if not r:i+=1;continue
            q=i+1
            while q<len(X)-1 and q-i<5 and labels[q,j]==r:q+=1
            pts.extend([[X[i],y,0.],[X[q],y,0.],[X[q],y+H,0.],[X[i],y+H,0.]])
            kind.append(r);i=q
    pts=np.asarray(pts)
    tr=transfer(local['n'],local['ids'],pts)
    first=int(local['first']);r=local['R'][first::2]
    u=local['displacement'][first//2:,:,:2].astype(float)*.001
    points=pts[None,:,:2]+[0.,S['floor_offset_mm']]+np.stack([tr@z for z in u])
    case=np.array([[-9,-3.25],[9,-3.25],[9,3.25],[-9,3.25]])
    bay=r[:,None,0,:2]+np.einsum('ni,tji->tnj',case,r[:,3:5,:2])
    coords=np.concatenate([points,bay],axis=1).reshape(len(r),-1,4,2)
    colors=[WHITE,GEL,*CORES,BAY]
    return coords,[colors[i] for i in kind]+[BAY]

def prepare(directory,t):
    path=directory/'tracks'/(t+'.npz')
    if not path.exists():return None
    local=load(path)
    rec=read(directory/'runs'/(t+'.json'))
    d=design(rec['design'])
    coords,colors=pieces(d,local)
    start=int(local['first'])
    return dict(pts=coords,colors=colors,cm=local['cm'][start::2,:2],reaction=local['force'][::2],
                weight=rec['mg']*.00981,start=start,J=rec['J'],valid=rec['valid'])

def save(path,seq,cols,rows,heading,follow=False,small=False):
    if path.exists():return
    good=[v for _,v in seq if v is not None]
    if not good:return
    frames=min(len(v['pts']) for v in good)
    width,height=(458,181) if small else (620,259)
    W=width*cols;Hgt=height*rows+142
    def relative(v):
        a=v['pts'].copy()
        if follow:a[:,:,:,0]-=v['cm'][:,None,None,0]
        return a
    arrays=[relative(v).reshape(-1,2) for v in good]
    xmin=min(q[:,0].min() for q in arrays);xmax=max(q[:,0].max() for q in arrays)
    height_max=max(q[:,1].max() for q in arrays)
    sc=min((width-35)/(xmax-xmin+4),(height-73)/max(18,height_max+2))
    mid=(xmin+xmax)/2
    images=[]
    for i in range(frames):
        phase=(good[0]['start']+2*i)/40
        p=Page(W,Hgt,heading,'%.2f T    /    '%phase+('质心跟随' if follow else '固定地面'),'同相位运动    ·    位移与形变等比',s=1)
        for j,(name,a) in enumerate(seq):
            x=(j%cols)*width;y=84+(j//cols)*height
            p.line([(x,y),(x,y+height)]);p.line([(x,y+height),(x+width,y+height)])
            p.text(x+15,y+22,name,15,INK,True)
            if a is None:
                p.text(x+width/2,y+height/2,'无完整轨迹',15,MUTE,False,'mm');continue
            gnd=y+height-32
            origin=np.array([x+width/2-(mid+(a['cm'][i,0] if follow else 0))*sc,gnd])
            def pixel(pt):return np.asarray(pt)*[sc,-sc]+origin
            u=np.rint(pixel(a['pts'][i])).astype(int).reshape(-1,8).tolist()
            for poly,col in zip(u,a['colors']):p.d.polygon(poly,fill=col)
            p.line([(x+8,gnd),(x+width-8,gnd)],INK,1.5)
            cm=a['cm'][i];v=pixel(cm)
            p.dot(*v,4.5,INK);p.dot(*v,3,GOLD)
            mag,offset,_=a['reaction'][i]
            if mag>=.01*a['weight']:
                z=pixel([cm[0]+offset,0])[0]
                p.dot(z,gnd,4,RED)
                p.line([(z,gnd+10),(z,gnd)],RED,2)
            dx=cm[0]-a['cm'][0,0]
            p.text(x+width-15,y+22,'ΔX  %+.3f mm'%dx,14,TEAL if a['valid'] else RED,True,'rm')
            p.text(x+14,gnd+19,'数值通过' if a['valid'] else '数值未通过',12,TEAL if a['valid'] else RED)
            if a['J'] is not None:p.text(x+width-14,gnd+19,'J   %+.4f mm/周期'%a['J'],12,MUTE,False,'rm')
        p.legend(Hgt-29,[(GOLD,'全质量质心'),(RED,'压力中心'),(GEL,'纯胶'),(BAY,'电子舱')])
        p.line([(W-115-sc*20,Hgt-29),(W-115,Hgt-29)],INK,3)
        p.text(W-98,Hgt-29,'20 mm',14,INK)
        im=p.final()
        if i==0:pal=im.quantize(colors=245)
        images.append(im.quantize(palette=pal,dither=Image.Dither.NONE))
    path.parent.mkdir(exist_ok=True,parents=True)
    tmp=path.with_suffix('.part')
    images[0].save(tmp,format='GIF',save_all=True,append_images=images[1:],
             duration=[100]*(frames-1)+[950],disposal=1,loop=0,optimize=True)
    tmp.replace(path)
    log('movie',path,frames)
def screen_movie(original=False):
    p=OUT/'original' if original else OUT
    items=read(BASE/'selection.json')
    tags=[items[k]['chosen'][j] for j in range(4) for k in items if j<len(items[k]['chosen'])]
    data=[(t,prepare(p,t+'_pre')) for t in tags]
    save(ART/('first_screen.gif' if original else 'screen.gif'),data,3,4,
         ('原罚刚度' if original else '纠偏后')+'    /    同一批十二件的 3T–4T 初筛',small=True)

if __name__=='__main__':screen_movie('original' in sys.argv)
