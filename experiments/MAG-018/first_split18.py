"""First measured branch comparison. Keep the two launch cycles separate."""
from evidence18 import *
from axis_eval18 import gap
from morph18 import design,measure

def summarize_split(lock,ms):
    names=[lock['base'],'A01d','B01d']
    if names[0]!='C07' or not all(ms.get(n,{}).get('solved') for n in names):return []
    if not all((OUT/f'branch_{b}.json').is_file() and b+'01d' in read(OUT/f'branch_{b}.json')['accepted'] for b in 'AB'):return []
    for n in names:
        s=read(OUT/'native'/(n+'.json'))['spec']
        assert (s['pose'],s['rig'],s['level'],s['driven'])==(lock['pose'],lock['rig'],'L',2)
    traces=[paths(n) for n in names];T=lock['rig']['T']
    inc=np.array([np.stack([np.diff(t[k][2*T::T]) for k in ('X','Z','bx','bz')],axis=1) for t in traces])
    np.testing.assert_allclose(inc,[ms[n]['full']['cycles'] for n in names],atol=2e-8,rtol=0)
    vals=np.concatenate((inc,inc.mean(axis=1,keepdims=True)),axis=1)
    ang=lambda z:np.degrees(np.arctan2(z[...,1],z[...,0]))
    ab=ang(vals[...,2:]);aw=ang(vals[...,:2]);gb=gap(ab[1],ab[2]);gw=gap(aw[1],aw[2])
    key='17_first_split'
    save=cached(key,[sha(Path(__file__))]+[ms[n]['trace_sha'] for n in names])
    table=OUT/'first_split.json'
    if save or not table.is_file():
        geo=measure(design(names[1])[1],design(names[2])[1])
        put(table,dict(cases=names,cycles=['first','second','two_cycle_mean'],columns=['X','Z','body_X','body_Z'],
            vectors=vals,body_angles=ab,world_angles=aw,gap_body=gb,gap_world=gw,geometry_A_vs_B=geo,
            mean_share_second_step_lateral_gap=float((inc[1,1,3]-inc[2,1,3])/(inc[1,:,3]-inc[2,:,3]).sum())))
    v=read(table)
    if save:
        f=plate(f'首轮改形后，平均方向相差 {gb[2]:.2f}°，差异集中在第二步',
                f'同一中线球磁体和充磁角。箭头表示按 PCB 朝向逐帧投影后的净位移。第一步方向仅相差 {gb[0]:.2f}°。',17,'COMSOL   /   L')
        colors=[NOTE,BLUE,TEAL]
        for i,(n,c) in enumerate(zip(['初形   C07','纵向分支   A01d','横向分支   B01d'],colors)):
            label(f,.088+i*.175,.801,n,11.4,c,1)
        label(f,.93,.801,f"两形之间表面 RMS    {geo['rms_um']:.1f} μm",11.4,INK,1,'right')
        for j,k in enumerate([2,1]):
            x0=[.087,.577][j]
            lbl=['两周期平均    /    mm 每周期','单看第二步    /    mm'][j]
            label(f,x0,.718,lbl,13,INK,1)
            ax=f.add_axes([x0,.264,[.394,.335][j],.405])
            ax.grid(True,c=GRID,lw=.55);ax.set_axisbelow(True)
            ax.set_aspect('equal',adjustable='box')
            ax.axvline(0,c=NOTE,lw=.8);ax.axhline(0,c=NOTE,lw=.8)
            ax.set_xlim(*[(-.055,1.13),(-.37,.365)][j])
            ax.set_ylim(*[(-.445,.195),(-.54,.137)][j])
            ax.set_xlabel('机体 X',labelpad=6);ax.set_ylabel('机体 Z')
            for i,(n,c) in enumerate(zip(['初形','A','B'],colors)):
                x,y=vals[i,k,2:]
                ax.annotate('',xy=(x,y),xytext=(0,0),arrowprops=dict(arrowstyle='-|>',shrinkA=0,shrinkB=0,lw=2.2,color=c,mutation_scale=13))
                text=f'{n}   {ab[i,k]:+.1f}°' if j==0 else f'{n}   {np.hypot(x,y):.3f} mm'
                ax.annotate(text,(x,y),xytext=(7,2),ha='left',va='center',textcoords='offset points',
                            weight='bold',fontsize=10,color=c,bbox=dict(fc='white',ec='none',alpha=.89,pad=.5))
            ax.scatter([0],[0],s=22,color=INK,zorder=5)
        label(f,.088,.142,'两周期内两支均以前进为主。',10.7,NOTE)
        label(f,.557,.142,'第二步 A 接近停滞，B 主要沿负 Z 移动。',10.7,NOTE)
        foot(f,'两幅图各自等比例，量程不同。箭头连接起点和终点，不表示周期内路径。','MAG-018    ·    首轮短程')
        export(f,key);save()
    return ['','## 首轮双分支的方向差来自哪一步','',
       '![两步分别比较](figures/17_first_split.png)','',
       f"两支实际几何差为 {v['geometry_A_vs_B']['rms_um']:.2f} μm RMS。两周期平均运动方向在机体系相差 {gb[2]:.2f}°，在世界系相差 {gw[2]:.2f}°，均低于 25° 参考线。第一步机体方向相差 {gb[0]:.2f}°。第二步贡献了两支横向净位移差的 {v['mean_share_second_step_lateral_gap']:.1%}。A 第二步很短，此时不宜单看夹角。[周期向量、角度与形态差](results/first_split.json)",'',
       '| 试件 | 第一步机体 X / Z mm | 第二步机体 X / Z mm | 两步平均运动角 | 最大绝对偏航 |',
       '|---|---:|---:|---:|---:|']+[
       f"| {n} | {inc[i,0,2]:+.4f} / {inc[i,0,3]:+.4f} | {inc[i,1,2]:+.4f} / {inc[i,1,3]:+.4f} | {ab[i,2]:+.2f}° | {ms[n]['full']['heading_max']:.2f}° |" for i,n in enumerate(names)]+['',
       '首轮 A 的横移净值减小包含两步方向抵消。B 的第二步出现横向净移动，首步仍近似向前。当前证据只覆盖粗网格首轮，不能证明持续横行。']
