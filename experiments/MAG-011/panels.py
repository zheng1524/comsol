"""Generate all actual trials from archived designs and trajectories. No synthetic stages."""
from comparison import *
from trajectory import notes,best

def series(phase):
    export()
    trial=notes()
    states=[('K3_033','初形 · 未通过'),('K3_033_diag','首步 · 新基准')]
    for r in trial:
        if (OUT/'designs'/(r['tag']+'.json')).exists():
            states.append((r['tag'],'接受' if r['accepted'] else ('数值未过' if not r.get('valid') else '拒步')))
    p=Page(1480,160+304*len(states),'三芯沿同一轨迹的几何变化','每行均为真实设计    ·    叠图相对该次试更的起点','09    实际轮次')
    p.key(112);p.legend(112,[(INK,'旧轮廓'),(RED,'新轮廓')],1120)
    for i,(t,label) in enumerate(states):
        u=147+304*i
        r=result(t)
        f=fields_of(design(t));c=np.array(design(t)['spec']['bay'])
        p.rect(18,u,1440,40,BG)
        p.text(32,u+20,t+'     /     '+label,17,TEAL if r['valid'] else RED,True)
        p.text(1442,u+20,'J  %+.5f  mm/周期'%r['J'] if r['J'] is not None else '积分保护中断',16,INK,True,'rm')
        shadow(p,193,u+109,3.18,f,c)
        draw_shape(p,22,u+191,3.34,f,c,'side','cores')
        draw_shape(p,389,u+72,3.34,f,c,'mid',angles=design(t)['angles'])
        draw_shape(p,389,u+172,3.34,f,c,'top')
        if i:
            b=read(OUT/'decisions'/(t+'.json'))['base']
            old=fields_of(design(b))
            draw_shape(p,750,u+72,3.34,f,c,'mid','overlay',baseline=old)
            draw_shape(p,750,u+172,3.34,f,c,'top','overlay',baseline=old)
            draw_shape(p,1100,u+72,3.34,f,c,'mid','delta',baseline=old)
            draw_shape(p,1100,u+172,3.34,f,c,'top','delta',baseline=old)
        else:
            p.text(769,u+144,'原始初形，无材料差分。',16,MUTE)
        for x,a in zip([187,556,921,1268],['斜视与独立芯','中央纵剖与底视','真实比例叠合','红增蓝减']):
            p.text(x,u+277,a,15,MUTE,False,'mm')
    p.save(ART/('history_'+phase+'.png'))
    tags=[t for t,_ in states if result(t)['J'] is not None]
    space(tags,'history_'+phase)
    seq=[(t+'    '+label,prepare(OUT,t)) for t,label in states]
    for follow in [False,True]:
        name=phase+('_follow' if follow else '_fixed')+'.gif'
        save(ART/name,seq,2,(len(seq)+1)//2,'三芯   /   各次试更同相位对照',follow)
    log('updated panels',phase,len(states),best())
if __name__=='__main__':series(sys.argv[1] if len(sys.argv)>1 else 'front')
