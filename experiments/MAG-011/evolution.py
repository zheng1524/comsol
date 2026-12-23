"""Freeze colours and scales across the real trials of one robot, including rejected proposals."""
from movie import *
from shape import Basis
from survey import reasons,table

def order(tag):
    path=OUT/'decisions'
    v=[read(f) for f in path.glob(tag+'_r*.json')]
    return sorted([r for r in v if r['mode']=='joint'],key=lambda r:r['tag'])

def normals(f,mult=1):
    p=edge(f)
    keep=p[::max(1,len(p)//9000)]
    return keep

def shadow(p,x,y,ratio,f,c):
    # Fixed orthographic look direction. The three-dimensional voxel samples are depth-sorted by layer.
    a=.39
    mat=np.array([[.966,-.08],[.0,-.94],[.259,.33]])
    origin=np.array([x,y])
    for i,u in enumerate([*f,None]):
        if u is None:
            q=XYZ[(abs(XYZ-c)<=DIM/2).all(1)]
            color=BAY
        else:
            q=edge(u);color='#B9E6DF' if i==0 else CORES[i-1]
        uv=np.rint(((q-[50,9,0])@mat*ratio+origin)*p.s).astype(int)
        sub=uv.min(0)-6
        pts=uv-sub
        raster=np.zeros(tuple(pts.max(0)[::-1]+7),dtype='u1')
        raster[pts[:,1],pts[:,0]]=255
        mask=nd.maximum_filter(raster,size=max(3,int(.54*ratio*p.s)+1))
        mask=nd.binary_fill_holes(mask).astype('u1')*255
        ink=Image.new('RGB',tuple(mask.shape[::-1]),color)
        p.im.paste(ink,tuple(sub),Image.fromarray(mask))

def official():
    info=read(OUT/'qualified.json')
    picks=info['selected']
    reps=read(OUT/'representatives.json')
    p=Page(1550,1010,'各组初筛首选与三视图','Z = 0 纵剖、底视、端视均为同一比例','05    入选几何')
    p.key(111)
    p.text(1517,111,'红字为未通过完整数值检查的样本，其位移仅作诊断。',15,MUTE,False,'rm')
    for i,k in enumerate(('1','2','3')):
        x=i*509+21
        t=picks.get(k,reps[k]['tag'])
        if not t:
            p.text(x,175,k+' 芯 · 无有效初筛构型',18,RED,True);continue
        r=result(t);d=design(t);f=fields_of(d)
        c=np.array(d['spec']['bay'])
        cert=read(OUT/'seeds'/(t+'.json'))['check']
        color=TEAL if k in picks else RED
        p.rect(x,147,484,54,BG)
        p.text(x+13,174,t,20,color,True)
        p.text(x+472,174,'正式起点' if k in picks else '8T 未通过',17,color,True,'rm')
        shadow(p,x+241,298,4.25,f,c)
        draw_shape(p,x+7,400,4.6,f,c,'mid',angles=d['angles'])
        draw_shape(p,x+7,515,4.6,f,c,'top')
        draw_shape(p,x+12,663,4.6,f,c,'end')
        p.text(x+157,683,'包络  %.2f × %.2f × %.2f mm'%tuple(cert['spans']),15,INK,True)
        p.text(x+157,717,'舱心  (%.2f, %.2f, %.2f) mm'%tuple(c),15,MUTE)
        p.text(x+12,786,'芯体积    '+' / '.join('%.1f'%z for z in cert['cores'])+' mm³',16,INK,True)
        p.text(x+12,827,'最小间距 %.2f mm     纯胶 %.1f mm³'%(cert['min_gap'],cert['gel']),16,MUTE)
        p.text(x+12,870,'J   %+.4f mm/周期'%r['J'] if r['J'] is not None else '积分中断',17,color,True)
        p.text(x+12,909,'数值检查    '+reasons(r),15,color)
        if i:p.line([(x-13,149),(x-13,938)])
    p.line([(36,970),(128,970)],INK,3);p.text(145,970,'20 mm',15)
    p.text(1517,970,'斜视图显示外包络与嵌件投影，电子舱固定于设计坐标，运动中保留六自由度。',15,MUTE,False,'rm')
    p.save(ART/'starts.png')

def step_map(t):
    r=read(OUT/'decisions'/(t+'.json'))
    plan=read(OUT/'plans'/(t+'.json'))
    if not plan['feasible']:return
    old=design(r['base']);f=fields_of(old)
    c=np.array(old['spec']['bay'])
    new=fields_of(design(t));b=Basis(f,c,plan['step']['patch'])
    raw=[q+u for q,u in zip(f,b.move(plan['raw']))]
    proj=[q+u for q,u in zip(f,b.move(plan['projected']))]
    p=Page(1540,873,t+'   /   材料如何迁移','红色增材    ·    蓝色减材    ·    坐标比例 1∶1','逐轮几何')
    for j,(a,title) in enumerate([(raw,'原始物理建议'),(proj,'守恒切向投影'),(new,'制造检查后的实际变化')]):
        x=19+j*506
        p.rect(x,114,487,43,BG)
        p.text(x+12,135,title,17,INK,True)
        draw_shape(p,x+7,171,4.6,a,c,'mid','delta',baseline=f)
        draw_shape(p,x+7,273,4.6,a,c,'top','delta',baseline=f)
        # Signed field differences near each boundary explain changes below one raster pixel.
        delta=np.zeros((SH[0],SH[1]))
        for prev,cur in zip(f,a):
            pick=np.argmin(abs(prev),axis=2)
            near=np.take_along_axis(cur-prev,pick[:,:,None],axis=2)[:,:,0]
            flag=(np.max(prev,axis=2)>-.4)&(abs(near)>abs(delta))
            delta[flag]=near[flag]
        p.bitmap(x+7,441,469,92,heat(delta.T[::-1],hi=.4,signed=True))
        p.text(x+7,418,'近边界场增量，色标 ±0.40 mm',14,MUTE)
        draw_shape(p,x+7,596,4.6,a,c,'mid','overlay',baseline=f)
        p.text(x+7,571,'纵剖叠合   ·   深色为本步起点',14,MUTE)
    p.text(30,732,'实际边界变化     '+ '     '.join(('外形' if j==0 else f'芯 {j}')+'   RMS %.4f   P95 %.4f   峰值 %.4f'%(a['rms'],a['p95'],a['peak']) for j,a in enumerate(plan['displacement'])),14,INK,True)
    p.text(30,777,'实际转移体积     '+'      '.join(('外形' if j==0 else f'芯 {j}')+'   +%.3f   −%.3f mm³'%(a['add_mm3'],a['remove_mm3']) for j,a in enumerate(plan['displacement'])),15,MUTE)
    p.text(30,827,'位移单位 mm。热图按 Z 射线显示绝对值最大的相界变化。原始建议和切向投影只用于诊断，只有最右列进入独立正算。',15,MUTE)
    p.save(ART/(t+'_changes.png'))
    if plan['patch'] is not None:
        p=Page(1500,442,t+'   /   承载与局部外形','XZ 参考平面    ·    左端 X = 0','局部接触')
        share=np.array(plan['patch']['share'])
        pressure=share[-2:].mean(0)
        # Evaluate the vertical control term at the first occupied level with the actual 3-D weights.
        level=(f[0]>0).argmax(1)
        weight=np.take_along_axis(b.w,level[:,None,:],axis=1)[:,0]
        h=weight*b.lift('local',plan['step']['q']['local'])[:,0] if 'local' in plan['step']['q'] else np.zeros_like(b.mask)
        for j,(data,title,detail) in enumerate([(heat(pressure.T[::-1],hi=max(.001,pressure.max())),'最后两周期承载份额','峰值 %.1f%%'%(pressure.max()*100)),
               (heat(weight.T[::-1]),'底面实际分配权重 w','0 至 1，浅色为 0'),
               (heat(h.T[::-1],hi=.20,signed=True),'落地的局部项 w Δh，红色向下','峰值 %.4f mm'%abs(h).max())]):
            x=23+j*494
            p.text(x,139,title,18,INK,True)
            p.bitmap(x,179,459,116,data,Image.Resampling.NEAREST if j==0 else Image.Resampling.BILINEAR)
            p.text(x,328,detail,15,MUTE)
        p.text(24,390,'按 17 × 4 小片汇总。权重另受朝向、舱窗和单值底面限制。右图为局部项，全部投影及体积修正后的增减见材料迁移图。',15,MUTE)
        p.save(ART/(t+'_patch.png'))

if __name__=='__main__':official()
