"""Reproducible external speed comparison and single-direction intervention ledger.
Read all scored E traces. A negative signed velocity cannot be presented as progress.
"""
from compare_drive import *
from basis_e import m
from paths_e import E
LEVELS=['外壳几何','芯 1 几何','芯 2 几何','芯 1 转角','芯 2 转角']
def record(name):
    b=load_json(S/'metrics'/(name+'.json'))
    assert b['name']==name and b['route']!='HOLD' and b['samples']==1201
    d=read(S/'traces'/(name+'.csv'))
    assert np.array_equal(d['ms'],np.arange(1201))
    dx=np.diff(d['X_mm'][300:])
    positive=np.maximum(dx,0).sum()
    back=np.maximum(-dx,0).sum()
    s=b['S6_mm']
    np.testing.assert_allclose([positive-back,back,sum(b['dx'])],[s,sum(b['back']),s],rtol=0,atol=2.e-7)
    L=load_json(REF/'benchmark.json')
    target=L['main']['v_mm_s']
    span=L['main']['rest_foot_span_mm']
    entry=load_json(S/'plans'/(name+'.json')) if len(name)>2 else {'role':'initial'}
    _,a,r=m.restore(name)
    assert r['key']==b['key']
    length=np.ptp(m.edge(a[0])[:,0])
    goal=.9*target
    v=s/.9
    return dict(name=name,role=entry['role'],eligible=b['eligible'],failed=b['failed'],Lx_mm=length,
        mass_g=r['geometry']['mg']/1000,S6_mm=s,v_mm_s=v,spans_s=v/length,mm_turn=s/6,
        gross_forward_mm=positive,gross_back_mm=back,required_v_mm_s=target,
        signed_deficit_mm_s=target-v,required_mm=goal,shortfall_mm=goal-s,signed_ratio=s/goal,
        target_by_rest_span_mm=goal*length/span,
        match_main=bool(b['eligible'] and v>=target),match_size=bool(b['eligible'] and v>=L['size']['v_mm_s']),
        match_drive=bool(b['eligible'] and v>=L['drive']['v_mm_s']))
def probe(rows):
    keys=['gross_forward_mm','gross_back_mm','S6_mm']
    out=[]
    for lab,base in [('G_P','G0'),('C_S','C0')]:
        b=rows[base]
        for k in range(5):
            name=lab+'_%03d'%(k+1)
            r=rows[name];p=load_json(S/'plans'/(name+'.json'))
            assert p['parent']==base and p['role']=='probe' and p['coords'][k]>.5
            assert np.max(np.abs(np.delete(p['coords'],k)))<1e-6
            assert max([z['peak'] for j,z in enumerate(p['changes']) if j!=k])<1e-6
            assert max([abs(v) for j,v in enumerate(p['angle_change_deg']) if j+3!=k])<1.e-7
            metric=lambda z:load_json(S/'metrics'/(z+'.json'))
            pa,pb=metric(name),metric(base)
            net=[1000*(r[j]-b[j]) for j in keys]
            df=read(S/'traces'/(name+'.csv'))['X_mm']-read(S/'traces'/(base+'.csv'))['X_mm']
            parts=np.diff(df[(np.arange(6)*150+300)[:,None]+[0,37,75,112,150]],axis=1).sum(0)*1e3
            assert abs(parts.sum()-net[-1])<1.e-5 and abs(net[0]-net[1]-net[2])<1.e-5
            out.append(dict(parent=base,name=name,variable=LEVELS[k],measured_coord=p['coords'][k],
                 rms_mm=p['changes'][k]['rms'] if k<3 else None,angle_deg=p['angle_change_deg'][k-3] if k>=3 else None,
                 delta_forward_um=net[0],saved_retreat_um=-net[1],delta_S6_um=net[2],
                 delta_peak_bw=pa['peak_bw']-pb['peak_bw'],delta_roll_deg=pa['roll_deg']-pb['roll_deg'],
                 **{'q%d_um'%(j+1):float(v) for j,v in enumerate(parts)},eligible=r['eligible']))
    csv_file(REF/'probes.csv',out)
    return out
def contributions(items):
    theme()
    fig=plt.figure(figsize=(12,6.4))
    fig.text(.045,.922,'一次只动一项，究竟改变了前行还是回退？',size=18,weight='bold')
    fig.text(.045,.859,'10 次完整 COMSOL 方向试探  ·  每行相对于本列初形  ·  所有构型六圈仍净后退',color=MUTED,size=11)
    for j,(base,arr) in enumerate([('G0',items[:5]),('C0',items[5:])]):
        left=.126+j*.495
        ax=fig.add_axes([left,.245,.346,.463])
        data=np.array([[r[k] for k in ('delta_forward_um','saved_retreat_um','delta_S6_um')] for r in arr])
        limit=abs(data).max()*1.22
        ax.set_xlim(-limit,limit)
        ax.set_ylim(4.5,-.5)
        ax.axvline(0,color='#879ca7',lw=.9)
        for y in range(5):
            ax.axhline(y+.5,color='#e1e8ec',lw=.8)
        for k,col in enumerate([BLUE,'#d58a22']):
            ax.barh(np.arange(5)+(-.14 if k==0 else .14),data[:,k],height=.21,color=col,alpha=.9)
        for ii,z in enumerate(data[:,2]):
            ax.plot(z,ii,'D',markersize=6,color=INK,markeredgewidth=.8,markeredgecolor='white')
            ax.annotate(f'{z:+.3f}',(z,ii),xytext=(6 if z>=0 else -6,0),textcoords='offset points',ha='left' if z>=0 else 'right',
                 va='center',size=9,color=INK,weight='bold',bbox=dict(facecolor='white',alpha=.85,ec='none',pad=.6))
        ax.set_yticks(range(5),LEVELS)
        ax.set_xlabel('六圈位移差  /  μm')
        ax.set_title(base+'    联合更新前的局部响应',loc='left',size=12)
        ax.tick_params(axis='y',length=0,pad=9)
        ax.spines['left'].set_visible(False)
    for pos,col,lab in [(0.18,BLUE,'向前累计行程的增加'),(.409,'#c97a13','向后累计行程的减少'),(.638,INK,'两项相加得到净位移变化')]:
        fig.text(pos,.126,('■  ' if col!=INK else '◆  ')+lab,color=col,weight='bold')
    fig.text(.045,.046,'两列独立标尺。几何为各自定体积方向的正向扰动，RMS 约 7 μm，角度各 +0.144°。局部响应低于推进门槛，不表示最终贡献比例。',color=MUTED,size=9.5)
    fig.savefig(REF/'probes.png',dpi=165);plt.close(fig)
def scores(rows):
    theme()
    bench=load_json(REF/'benchmark.json')
    shown=['H0']
    for ch in ['P','S']:
        state=load_json(S/'lineage'/(ch+'.json'))
        shown.extend([state['root'],state['parent']])
    shown=list(dict.fromkeys(shown))
    assert all(n in rows for n in shown)
    entries=[(i,rows[i]['v_mm_s'],GREEN if rows[i]['eligible'] else RED) for i in shown]
    entries.extend([('Conn   同尺寸',bench['size']['v_mm_s'],MUTED),('Shen   同驱动类型',bench['drive']['v_mm_s'],MUTED),('Javadi   主基线',bench['main']['v_mm_s'],BLUE)])
    fig=plt.figure(figsize=(12,6.4))
    fig.text(.045,.925,'按整机净推进比较速度',weight='bold',size=19)
    fig.text(.045,.86,'在 900 ms 内走到主基线所需的 33.66 mm，400 rpm 时每圈需要净前进 5.61 mm。',size=11,color=MUTED)
    ax=fig.add_axes([.19,.21,.7,.55])
    for j,(n,v,c) in enumerate(entries):
        ax.plot([0,v],[j,j],lw=3.5,color=c,solid_capstyle='round')
        ax.plot(v,j,'o',ms=8,color=c)
        ax.annotate(f'{v:+.3f}' if n in rows else f'{v:.1f}',(max(0,v),j),xytext=(9,0),textcoords='offset points',ha='left',va='center',weight='bold',color=c,fontsize=11)
    ax.set_xlim(min(-5,min(a[1] for a in entries)-1),max(42,max(a[1] for a in entries)+4))
    ax.set_ylim(len(entries)-.45,-.55);ax.axvline(0,color='#96a9b3',lw=.8,zorder=0)
    ax.axhline(len(shown)-.5,color='#96a9b3',lw=.8,ls='--')
    ax.set_yticks(range(len(entries)),[a[0] for a in entries])
    ax.spines['left'].set_visible(False)
    ax.tick_params(axis='y',length=0)
    ax.grid(axis='x',alpha=.15);ax.set_xlabel('有符号平均速度  /  mm/s')
    fig.text(.045,.052,'上方为固定球磁下的 COMSOL 结果，红色表示未通过全部筛查。下方实物的驱动、表面、载荷和测量窗有差异。Shen 为牵引速度约值。',color=MUTED,size=9.5)
    fig.savefig(REF/'speed.png',dpi=160);plt.close(fig)
if __name__=='__main__':
    names=[p.stem for p in sorted((S/'metrics').glob('*.json')) if (S/'traces'/(p.stem+'.csv')).exists()]
    rows={n:record(n) for n in names}
    csv_file(REF/'speed.csv',list(rows.values()))
    items=probe(rows)
    contributions(items);scores(rows)
    print(len(rows),'verified',rows['H0'])
