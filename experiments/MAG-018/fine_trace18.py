"""Read V01, compare matched startup cycles and show all six driven cycles."""
from evidence18 import *
def reference(ms):
    n='V01';v=ms[n];s=v['full'];T=v['rig']['T']
    if not (OUT/'fine_review/V01.json').exists():return []
    a=read(OUT/'fine_review/V01.json')
    ref=read(OUT/'axis_transfer.json')['low'];l=ms[ref]
    assert l['rig']==v['rig'] and l['root']==v['root']
    t=paths(n)[2*T:];p=paths(ref)[2*T:]
    d=np.asarray(s['cycles']);z=np.hypot(*d[:,:2].T)
    y=t['yaw']-t['yaw'][0];t0=np.arange(len(t))/T
    peaks=np.array([t['N_by_W'][T*j:T*(j+1)+1].max() for j in range(6)])
    stem='16_fine_reference'
    save=cached(stem,[sha(Path(__file__)),v['trace_sha'],l['trace_sha']])
    if save:
        f=plate('原网格六周期中，横移增长伴随大幅偏航','初形 019 A    /    X = 6 mm，h = 60 mm，侧偏为零    /    从旋转驱动开始计量，短程与全程独立求解',16,'COMSOL   /   H')
        label(f,.076,.795,'世界坐标中的轨迹和机身朝向',13.4,INK,1)
        ax=f.add_axes([.075,.188,.365,.55]);decorate(ax)
        ax.set_aspect('equal',adjustable='box');ax.set_xlabel('累计 X  /  mm');ax.set_ylabel('累计 Z  /  mm')
        x=t['X']-t['X'][0];w=t['Z']-t['Z'][0]
        ax.plot(x,w,c=BLUE,lw=1.75,label='原网格')
        ax.plot(p['X']-p['X'][0],p['Z']-p['Z'][0],c=RED,lw=1.6,ls='--',label='粗网格前两步')
        for i in range(7):
            k=i*T;psi=np.deg2rad(t['yaw'][k])
            ax.scatter(x[k],w[k],s=29,fc=BLUE,ec='white',lw=.65,zorder=4)
            ax.arrow(x[k],w[k],.96*np.cos(psi),.96*np.sin(psi),width=.035,head_width=.18,
                     head_length=.21,fc=TEAL,ec=TEAL,length_includes_head=True)
            ax.annotate(str(i),(x[k],w[k]),xytext=[(-9,7),(1,10),(25,-5),(-3,-14),(-14,3),(-12,3),(-4,-15)][i],
                        textcoords='offset points',color=INK,weight='bold',fontsize=9,
                        bbox=dict(fc='white',ec='none',alpha=.80,pad=.12))
        ax.set_xlim(min(x.min(),(p['X']-p['X'][0]).min())-.55,max(x.max()+1.4,7.4));ax.set_ylim(w.min()-1.15,1.4)
        ax.legend(loc='center right',bbox_to_anchor=(1.04,.64),frameon=False,fontsize=8.5)
        label(f,.081,.117,'圆点为周期末质心。绿色箭头为 PCB 纵轴。',9.3,NOTE)
        for j,(bot,ht,caption) in enumerate([(.561,.17,'世界平面净步长   /   mm'),(.354,.137,'相对驱动起点的偏航   /   °'),(.153,.125,'法向载荷   /   自重')]):
            left=.528
            label(f,left,bot+ht+.043,caption,11.3,INK,1)
            b=f.add_axes([left,bot,.395,ht]);decorate(b)
            b.set_xlim(0,6);b.set_xticks(range(7))
            if j<2:b.tick_params(labelbottom=False)
            else:b.set_xlabel('驱动周期',fontsize=9,labelpad=4)
            if j==0:
                b.bar(np.arange(6)+.5,z,.60,color=[BLUE if r>=1 else RED for r in z])
                b.axhline(1,c=RED,ls=(0,(4,3)),lw=1)
                for i,r in enumerate(z):b.text(i+.5,max(r+.25,1.22),f'{r:.2f}',color=INK,ha='center',fontsize=9.2)
                b.set_ylim(0,6.65);b.set_yticks([0,1,3,5])
            elif j==1:
                b.plot(t0,y,c=TEAL,lw=1.75);b.scatter(np.arange(7),y[::T],c=TEAL,s=20,clip_on=False)
                b.set_ylim(-3,50);b.set_yticks([0,20,40])
                b.text(5.78,39,f"{y[-1]:.1f}°",ha='right',weight='bold',c=TEAL)
            else:
                b.axhline(9,c=RED,ls=(0,(4,3)),lw=1);b.plot(t0,t['N_by_W'],c=BLUE,lw=1)
                b.set_ylim(0,15);b.set_yticks([0,5,9,14]);k=t['N_by_W'].argmax()
                b.scatter(t0[k],v['peak'],c=RED,s=25,zorder=5)
                b.text(t0[k]-.08,12.,f"{v['peak']:.2f}",ha='right',color=RED,weight='bold',fontsize=9)
        foot(f,'红虚线分别为每步 1 mm 与 9 倍自重的筛选线。原网格发生内部缩步，保留为探索证据。','MAG-018   ·   V01')
        export(f,stem);save()
    q=a['audit']
    doc=['', '![六周期逐步净位移、偏航与载荷](figures/16_fine_reference.png)','',
        f"初形 V01 保留全部 {len(t)+2*T} 个输出时刻。原日志的时间只显示五位有效数字，有 {q['repeated_printed_times']} 处相邻时刻显示相同。按 {q['count']} 个接受步的步长累加，每一步均与日志时间及非线性重试次数相符。最小内步 {q['min_step_ms']:.6f} ms，{q['substeps']} 步短于 1 ms。实际接受步覆盖至 {q['exact_final_ms']:.5f} ms，计分截至 1440 ms。未重跑、未改变物理参数或判据。锁定初形时记录的旧判定原样保存。当前结果仅作有缩步的探索证据。[核验记录](results/fine_review/V01.json) · [全部内步](results/fine_review/V01.csv) · [原始判定](results/fine_review/V01_original.json)",'',
        '| 周期 | 世界 X / Z mm | 机体 X / Z mm | 净步长 mm | 周期末相对偏航 | 载荷峰值 / 自重 |','|---|---:|---:|---:|---:|---:|']
    for i,(X,Z,bx,bz) in enumerate(d):
        doc.append(f"| {i+1} | {X:+.3f} / {Z:+.3f} | {bx:+.3f} / {bz:+.3f} | {z[i]:.3f} | {y[(i+1)*T]:+.2f}° | {peaks[i]:.2f} |")
    doc+=['',f"对齐前两步，{ref} 和 V01 第二步的机体 X 分别为 {l['full']['cycles'][1][2]:+.4f} 与 {d[1,2]:+.4f} mm，符号不一致。原网格后四步的机体 X / Z 为 {v['score']['bx']:+.4f} / {v['score']['bz']:+.4f} mm/周期。后续确实有机体横移，也有显著偏航和过高接触载荷，不能认定稳定横行。该算例是共同初形，未比较两个端点。"]
    return doc
