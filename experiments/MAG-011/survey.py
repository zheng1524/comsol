"""Visual and tabular evidence for all attempted geometries and both screens."""
from fig import *
import csv,io
from seed import initial
REASONS=dict(ok='几何通过',collision='预埋件或窗相交',outside='预埋件未包住',cover_or_bridge='覆胶或胶桥不足',
             disconnected='存在断开的实体',neck='内缩后出现细颈',thin='主体厚度不足',core_volume='单芯用量不足',volume='体积偏差',
             z_undercut='分模倒扣',domain='越过设计域',window='底窗不贯通',gel_split='胶体不连通',trapped_void='封闭空腔')
LABEL=dict(det='形变',occupied='穿透',upright='翻倒',port='窗触地',finite='非有限量',bond='黏结',support='支承')
def reasons(a):
    if 'checks' not in a:return '积分中断'
    return '、'.join(LABEL[k] for k,v in a['checks'].items() if not v) or '通过'
def table(p,rows,columns=()):
    heads=list(dict.fromkeys(list(columns)+[key for row in rows for key in row]))
    b=io.StringIO()
    w=csv.DictWriter(b,heads,lineterminator='\n')
    w.writeheader();w.writerows(rows)
    write(p,'\ufeff'+b.getvalue())
def rejected():
    rows=read(OUT/'population.json')
    codes=sorted(set(r['reason'] for r in rows)-{'ok'})
    p=Page(1460,400+244*((len(codes)+1)//2),'哪些随机初形被淘汰','每件只计首次失败原因    /    所有抽样均保留','01    制造筛选')
    for k in (1,2,3):
        data=[r for r in rows if r['K']==k and not r['extra']]
        count=sum(r['feasible'] for r in data)
        y=136+(k-1)*66
        p.text(30,y,str(k)+' 芯',20,INK,True)
        for i,r in enumerate(data):
            p.rect(114+17.6*i,y-12,14,25,TEAL if r['feasible'] else '#DA9171')
        p.text(1425,y,'%d / %d   %.1f%%'%(count,len(data),100*count/len(data)),18,INK,True,'rm')
    p.legend(329,[(TEAL,'通过'),('#DA9171','拒绝')])
    p.text(1425,329,'每格一件，按子种子顺序。下方每类展示第一件失败样本。',16,MUTE,False,'rm')
    for i,key in enumerate(codes):
        x=24+i%2*715;y=375+i//2*244
        items=[r for r in rows if r['reason']==key]
        z=read(OUT/'seeds'/(items[0]['tag']+'.json'))
        p.rect(x,y,692,43,BG)
        p.text(x+12,y+21,REASONS.get(key,key)+'    /    '+str(len(items))+' 件',19,INK,True)
        p.text(x+672,y+21,z['tag'],17,RED,True,'rm')
        f,_=initial(z['spec'])
        draw_shape(p,x+16,y+53,6.35,f,np.array(z['spec']['bay']),'side')
        counts=[sum(r['K']==k for r in items) for k in (1,2,3)]
        p.text(x+12,y+209,'单芯 %d     双芯 %d     三芯 %d'%tuple(counts),16,MUTE)
        if 'min_gap' in z['check']:p.text(x+674,y+209,'最小距离 %.3f mm'%z['check']['min_gap'],16,RED,False,'rm')
    p.save(ART/'rejections.png')
    records=[]
    for z in rows:
        a=read(OUT/'seeds'/(z['tag']+'.json'))
        c=a['check']
        records.append(dict(**z,bay=a['spec']['bay'],core_centers=[u['center'] for u in a['spec']['cores']],
            target=[u['target'] for u in a['spec']['cores']],actual=c.get('cores'),gel=c.get('gel'),
            min_gap=c.get('min_gap'),envelope=c.get('spans'),port=c.get('port_depth')))
    table(OUT/'attempts.csv',records)
def screen_rows():
    sel=read(OUT/'selection.json')
    rows=[]
    for source in ('original','corrected'):
        path=OUT/'original' if source=='original' else OUT
        if not (path/'representatives.json').exists():continue
        reps=read(path/'representatives.json')
        for k,group in sel.items():
            for t in group['chosen']:
                r=read(path/'runs'/(t+'_pre.json'))
                a={key:r.get(key) for key in ('deform','cop_span','slip_mm_per_cycle','flight','screen_J','penetration','hard_peak','bond','port','up','det_min','det_max','weight_ratio','mg','gel_error','core_error','valid')}
                rows.append(dict(source=source,K=k,tag=t,**a,reason=reasons(r),ranks=reps[k].get('rank',{}).get(t),
                      picked=t==reps[k]['tag']))
    table(OUT/'screen.csv',rows)
    return rows
def short_list():
    rows=screen_rows()
    a=[r for r in rows if r['source']=='corrected']
    if not a:return
    p=Page(1500,878,'启场后哪些构型仍然有效','4T 只作初筛    ·    进入 8T 后再做完整验收','04    接触与稳定性')
    p.text(26,113,'占据点最大穿透，mm',17,INK,True)
    p.legend(113,[('#E89160','原设置'),(TEAL,'纠偏后'),(RED,'0.25 mm 上限')],280)
    Xpos=[27,189,614,765,909,1040,1180]
    p.rect(18,142,1464,36,BG)
    for x,s in zip(Xpos,['构型','原设置与纠偏后','去刚体 RMS','承载迁移','滑移','舱轴最小 Y','纠偏后判定']):p.text(x,160,s,15,INK,True)
    maxdepth=max([u['penetration'] or 0 for u in rows]+[.5])
    for i,r in enumerate(a):
        y=204+i*50
        prev=next(v for v in rows if v['source']=='original' and v['tag']==r['tag'])
        p.text(27,y,r['tag']+('   ◆' if r['picked'] else ''),16,TEAL if r['picked'] else INK,True)
        for j,(q,col) in enumerate([(prev,'#E89160'),(r,TEAL)]):
            if q['penetration'] is not None:
                w=q['penetration']*330/maxdepth
                p.rect(189,y-13+15*j,w,10,col)
                p.text(197+w,y-8+15*j,'%.3f'%q['penetration'],11,MUTE)
        x=189+.25*330/maxdepth;p.line([(x,y-20),(x,y+20)],RED)
        for x,s in zip(Xpos[2:-1],['deform','cop_span','slip_mm_per_cycle','up']):
            p.text(x,y,'—' if r[s] is None else '%.3f'%r[s],16,INK)
        p.text(Xpos[-1],y,r['reason'],14,TEAL if r['valid'] else RED,True)
        p.line([(24,y+25),(1470,y+25)])
    p.text(27,821,'◆  按变形与承载迁移的平均名次选中。后三项运动量来自 3T–4T，距离单位 mm。',16,MUTE)
    p.text(27,852,'完整逐项数据见 screen.csv。初筛的位移不作 J，也不用于选样。',16,MUTE)
    p.save(ART/'screen.png')

if __name__=='__main__':
    if not (ART/'rejections.png').exists():rejected()
    short_list()
