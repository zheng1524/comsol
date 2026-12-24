"""Only reads MAG-012, never runs its solver."""
from common import *
import csv
OLD=Path(os.environ.get('MAG013_OLD',ROOT.parent/'MAG-012'/'study'))
NAMES=['D','tilt','lateral','weak']

def outputs(cm,R,ratio):
    a=cm[160:];z=a[:,2]-a[0,2]
    angle=np.arctan2(R[160:,:,5,1],R[160:,:,4,1])
    assert len(a)==161 and len(ratio)==160
    return np.array([(a[-1,0]-a[0,0])/4,np.mean(angle**2),np.mean(z**2),np.mean(np.maximum(0,.1-ratio)**2)])

def repeated(t):
    x=np.concatenate([t['x0']+.001*t['u'],t['R'][:,:,:2] if t['cm'].shape[-1]==2 else t['R'][:,:,0]],axis=1)
    d=x[160:]-t['cm'][160:,None,:];w=np.r_[t['mass'],t['mb']]
    return [np.sqrt((np.square(d[k:]-d[:-k]).sum(2)@w)/w.sum()).max() for k in (40,80)]

def audit():
    rows={}
    for tag in ['3163_019','3163_019_gradient','3163_019_joint','3163_019_fdP','3163_019_fdM','3109_015','3163_037']:
        for g in ('H','L'):
            if 'fd' in tag and g=='L':continue
            plane=tag=='3163_037'
            name=tag+('_2' if plane else '_3')+g
            t=load(OLD/'tracks'/(name+'.npz'))
            c=np.diff(t['cm'][160::40,0])
            row=rows[name]=dict(cycles=c,D=c.mean(),mu={'H':.55,'L':.18}[g])
            if plane:
                row.update(repeat=repeated(t),history=next(r['state'] for r in csv.DictReader((OLD/'candidates.csv').open()) if r['id']==tag))
                continue
            s=read(OLD/'solid'/(name+'.json'))
            ratio=t['pressure'][160:320].astype(float).sum(1)/((t['mass'].sum()+t['mb'].sum())*.00981)
            y=outputs(t['cm'],t['R'],ratio)
            flip=bool((t['R'][:,:,4,1]<=0).any())
            assert abs(y[0]-s['D'])<1e-10 and flip==s['flipped']
            row.update(outputs=y,peak=np.max(abs(t['roll']),axis=0),flipped=flip,below1=int((ratio<.01).sum()),min_N_Mg=ratio.min(),
                       air_ms=t['stats'][160:,8].max(),issues=s['issues'],old_pass=s['usable'],Z=t['cm'][-1,2]-t['cm'][160,2])
    def y(h,g='H'):return rows['3163_019'+h+'_3'+g]['outputs']
    h=.001
    r=dict(columns=NAMES,rows=rows,H_central=(y('_fdP')-y('_fdM'))/(2*h),H_old_D_adjoint=read(OLD/'plans'/'3163_019_accept.json')[0]['predicted'],
           full={g:{k:y('_'+k,g)-y('',g) for k in ['gradient','joint']} for g in 'HL'})
    assert abs(r['H_central'][0]-.574971)<1e-5 and abs(r['full']['H']['gradient'][0]-.776839)<1e-5
    assert rows['3163_019_gradient_3L']['below1']==9 and rows['3109_015_3H']['flipped']
    put(OUT/'archive.json',r)
    lines=['# MAG-012　存档复核','', '旧地面 H = 0.55，L = 0.18。位移单位 mm，均方侧倾用 rad²，均方横漂用 mm²，弱承载无量纲。','',
           '|存档|D|侧倾|横漂|弱承载|两件峰值 °|低于 1% 帧|无支撑 ms|旧拒绝项|','|---|---:|---:|---:|---:|---:|---:|---:|---|']
    for n,a in rows.items():
        if 'outputs' in a:
            lines+=['|'+n+'|'+'|'.join('%.7g'%v for v in a['outputs'])+'|%.3f / %.3f|%d|%.3g|%s|'%(*a['peak'],a['below1'],a['air_ms'],', '.join(a['issues']) or '通过')]
    lines+=['','|019 梯度方向|D|侧倾|横漂|弱承载|','|---|---:|---:|---:|---:|']
    for label,a in [('H 中心斜率 h=0.001',r['H_central']),('H 整步实测',r['full']['H']['gradient']),('L 整步实测',r['full']['L']['gradient'])]:
        lines+=['|'+label+'|'+'|'.join('%.8g'%v for v in a)+'|']
    lines+=['','H 旧 D 反传斜率 %.9f。其他三列只复算方向差分。弱承载来自存档节点反力，原始精度 float32。L 梯度件四步为 '%r['H_old_D_adjoint']+' / '.join('%.4f'%v for v in rows['3163_019_gradient_3L']['cycles'])+' mm。弱载计帧与积分步无支撑计时阈值不同，故能并存。3109_015 两地均出现刚件朝上轴倒置，并伴穿透及黏结越界。','']
    for g in 'HL':
        a=rows['3163_037_2'+g]
        lines+=['037 二维 '+g+' 四步 '+' / '.join('%.5f'%v for v in a['cycles'])+' mm，1T / 2T 误差 %.5f / %.5f mm。'%tuple(a['repeat']),'']
    lines+=['旧 037 以 H_transient 和 L_transient 出局，旧门槛同时考查 1T 重复和步幅变化。重复误差按去质心后的质量加权位移最大 RMS 复算，位移量化至 1 μm。二维信息不足以判断侧翻，换位后代也没有隔离其他几何差异。']
    write(OUT/'archive.md','\n'.join(lines)+'\n')
if __name__=='__main__':audit()

