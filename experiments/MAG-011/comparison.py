"""Isolated, independently recomputed geometry and motion evidence."""
from motion import *

def board(pairs):
    p=Page(1476,985,'身体与各芯的首步试更','四列同尺度    ·    未通过的起点与试更均不纳入优化','08    诊断试更')
    p.key(111)
    p.legend(111,[(INK,'原始轮廓'),(RED,'试更轮廓')],1040)
    for j,(t,end) in enumerate(pairs):
        ref=fields_of(design(t))
        for i,s in enumerate([t,end]):
            x=121+(2*j+i)*337
            if i==0:p.line([(x-4,146),(x-4,899)])
            p.rect(x+3,144,325,51,BG)
            p.text(x+15,169,s,17,INK,True)
            p.text(x+316,169,'诊断首步' if i else '初形',15,RED if i else MUTE,True,'rm')
            d=design(s);c=np.array(d['spec']['bay']);f=fields_of(d)
            shadow(p,x+168,276,2.95,f,c)
            draw_shape(p,x+5,364,3.18,f,c,'side','cores')
            draw_shape(p,x+5,457,3.18,f,c,'mid',angles=d['angles'])
            draw_shape(p,x+5,547,3.18,f,c,'top')
            draw_shape(p,x+5,666,3.18,f,c,'mid','overlay' if i else 'solid',baseline=ref if i else None)
            r=result(s)
            p.text(x+13,792,'J    %+.5f  mm/周期'%r['J'] if r['J'] is not None else '积分中断',16,INK,True)
            p.text(x+13,831,reasons(r),14,RED if not r['valid'] else TEAL)
            if i:
                z=read(OUT/'plans'/(s+'.json'))['displacement']
                p.text(x+13,874,'峰值位移  %.3f / %.3f mm'%(z[0]['peak'],max(v['peak'] for v in z[1:])),15,MUTE)
    for y,title in zip([276,396,490,586,700,790,832,875],['斜视','独立磁芯','纵剖','底视','等比叠合','复算','数值判定','身体 / 芯']):p.text(16,y,title,16,INK,True)
    p.line([(24,940),(87.6,940)],INK,3);p.text(99,940,'20 mm',14)
    p.text(1453,940,'独立磁芯按侧向投影显示。实际变化很小，请结合带符号的分相增减图阅读。此图只比较首步。',16,MUTE,False,'rm')
    p.save(ART/'comparison.png')

def export():
    rows=[];displacements=[];pairs=[]
    files=list((OUT/'decisions').glob('*.json'))
    for file in sorted(files,key=lambda f:(read(f)['round'],f.stem)):
        r=read(file);t=r['tag'];b=r['base']
        plan=read(OUT/'plans'/file.name)
        row=dict(tag=t,base=b,mode=r['mode'],round=r['round'],valid_base=result(b)['valid'],
                 feasible=plan['feasible'],J_base=r['J0'],predicted=r['predicted'],J_trial=r['J'],
                 delta_J=r.get('gain'),ratio=r.get('ratio'),accepted=r['accepted'],reason=r['reason'])
        if plan['feasible']:
            a=result(t)
            row.update(trial_valid=a['valid'],trial_checks=reasons(a),geometry_scale=plan['actual_scale'],
                       min_gap=plan['certificate']['min_gap'],gel=plan['certificate']['gel'],
                       cores=plan['certificate']['cores'],**plan['by_control'])
            for i,q in enumerate(plan['displacement']):
                displacements.append(dict(tag=t,part='core'+str(i) if i else 'shell',**q))
            if r['mode']=='diagnostic':pairs.append((b,t))
            if not (ART/(t+'_changes.png')).exists():step_map(t)
        rows.append(row)
    table(OUT/'updates.csv',rows)
    table(OUT/'displacement.csv',displacements)
    if not pairs:return
    board(pairs)
    tags=[t for pair in pairs for t in pair]
    cycles(pool()+[p.stem for p in files if (OUT/'runs'/p.name).exists()])
    space([t for t in tags if result(t)['J'] is not None],'trial')
    seq=[(t+('   /   初形' if i%2==0 else '   /   首步试更'),prepare(OUT,t)) for i,t in enumerate(tags)]
    for q in (False,True):
        save(ART/('follow.gif' if q else 'fixed.gif'),seq,2,len(pairs),'初形与第一步试更   /   仅用于失效诊断',q)
if __name__=='__main__':export()
