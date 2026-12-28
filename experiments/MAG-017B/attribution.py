"""Recompute MAG-017B's two paired comparisons from the committed trajectories only."""
import csv, json, io
from pathlib import Path
import numpy as np

BASE=Path(__file__).resolve().parent
STUDY=BASE/'study'
def data(key):
    return json.loads((STUDY/(key+'.json')).read_text(encoding='utf-8'))

def measure(label):
    run=data('runs/'+label)
    checks=data('checks/'+label)
    shape=data('design/'+run['name'])
    assert run['state']=='solved' and run['key']==shape['key']==checks['key']
    assert run['end']==.96 and run['dt']==.001 and run['trace']['consecutive']
    assert not run['trace']['retimed'] and checks['ok'],label
    assert run['code']==checks['code']
    with np.load(STUDY/'evidence'/(label+'.npz'),allow_pickle=False) as t:
        np.testing.assert_allclose(t['data'][:,0],np.arange(321)*.003,rtol=0,atol=1e-10)
        x=1000*t['data'][:,2]/t['data'][:,1]
        np.testing.assert_allclose(t['cm'][:,0],x,atol=1.e-10,rtol=0)
    quarters=np.diff(x[160::10]).reshape(4,4)
    cycles=quarters.sum(1)
    phase=quarters.mean(0)
    D=(x[320]-x[160])/4
    np.testing.assert_allclose(D,checks['signal_D_mm'],atol=1.e-10)
    np.testing.assert_allclose(quarters,checks['quarters_mm'],atol=1.e-10)
    np.testing.assert_allclose([phase.sum(),cycles.mean()],[D,D],atol=1.e-10)
    return run,shape,np.r_[D,cycles,phase]

def compare():
    c=data('shape_only')
    assert c['qualified'] and c['joint']==data('selection')['name']=='R4'
    dec=data('decisions/'+c['joint'])
    labs=[dec['baseline'],c['validation'],dec['validation'],'B0a8','C0v']
    runs,shapes,values=zip(*(measure(x) for x in labs))
    assert [r['name'] for r in runs]==['R3','R4s','R4','B0','C0']
    for i,j in ((0,1),(1,2),(3,4)):
        for key in ('mesh','settings','dt'):assert runs[i][key]==runs[j][key]
        for key in ('Q','tilt_deg'):assert shapes[i]['pose'][key]==shapes[j]['pose'][key]
    for i,j in ((1,2),(3,4)):
        assert shapes[i]['hashes']==shapes[j]['hashes']
        assert runs[i]['table']==runs[j]['table']
        assert shapes[i]['pose']['angles']!=shapes[j]['pose']['angles']
    assert shapes[0]['pose']['angles']==shapes[1]['pose']['angles']
    np.testing.assert_allclose(runs[0]['M_A_m'],runs[1]['M_A_m'],atol=1e-6,rtol=0)
    assert all(a!=b for a,b in zip(shapes[0]['hashes'],shapes[1]['hashes']))
    p,s,j,b,g=values
    np.testing.assert_allclose([p[0],s[0],j[0]],[c['D_parent'],c['D_shape'],c['D_joint']],rtol=0,atol=1e-10)
    diffs={'shape_old_angles':s-p,'angles_new_shape':j-s,'joint':j-p,'B05_common_minus_paired':g-b}
    np.testing.assert_allclose(diffs['shape_old_angles']+diffs['angles_new_shape'],diffs['joint'],rtol=0,atol=1e-12)
    return {**dict(zip(labs,values)),**diffs}

def save(rows):
    stream=io.StringIO()
    w=csv.writer(stream,lineterminator='\n')
    w.writerow(['quantity','D_mm_per_cycle','cycle5_mm','cycle6_mm','cycle7_mm','cycle8_mm','0_90_mm','90_180_mm','180_270_mm','270_360_mm'])
    for key,v in rows.items():w.writerow([key,*v])
    (STUDY/'contribution.csv').write_text(stream.getvalue(),encoding='utf-8',newline='\n')
    for key,v in rows.items():print(key,v.round(7))
    print('Shape, angle shares of R3 to R4 only',np.array([rows[k][0] for k in ('shape_old_angles','angles_new_shape')])/rows['joint'][0])

def plot(rows):
    import os
    import matplotlib as mpl
    mpl.use('Agg')
    from matplotlib import pyplot as plt,font_manager as fm
    from matplotlib.patches import Rectangle
    font=Path(os.environ.get('MAG_FONT','C:/Windows/Fonts/msyh.ttc'))
    if font.exists():
        fm.fontManager.addfont(str(font))
        mpl.rcParams['font.family']=fm.FontProperties(fname=str(font)).get_name()
    mpl.rcParams['axes.unicode_minus']=False
    ink,note='#132F41','#476374'
    colors=['#00786C','#BD4B2C']
    g,h=rows['shape_old_angles'],rows['angles_new_shape']
    total=rows['joint'][0]
    fig=plt.figure(figsize=(14,7.25),dpi=128,facecolor='white')
    def text(x,y,s,n=11,c=ink,w='normal',align='left'):
        fig.text(x,y,s,size=n,color=c,fontweight=w,ha=align,va='center')
    text(.048,.93,'R2 第四轮的推进增益来自哪里？',21,ink,'bold')
    text(.95,.93,f'联合增益  +{total:.5f} mm/周期',15,ink,'bold','right')
    text(.048,.866,'保持刚件位姿、网格和外场一致。先改外壳与双芯形状，再改变两芯的参考充磁角。',11,note)
    for i,(x,k,desc,col) in enumerate(zip([.048,.36,.67],['R3a8','R4sv','R4v'],
                ['R3 亲本','R4 新形状 + R3 旧角度','R4 新形状 + R4 新角度'],[ink,*colors])):
        fig.add_artist(Rectangle((x,.64),.277,.166,transform=fig.transFigure,facecolor='#f1f6f7',edgecolor='none',zorder=-1))
        text(x+.014,.765,desc,11,col,'bold')
        text(x+.014,.691,f"{rows[k][0]:.5f}",19,col,'bold')
        if i==0:text(x+.26,.690,'mm/周期',10,note,align='right')
        else:
            val=(g,h)[i-1][0]
            text(x+.26,.700,f'{val:+.5f}   ({val/total:.2%})',10.8,col,'bold','right')
    for x in [.343,.653]:text(x,.726,'→',19,note,'bold','center')
    for i,s in enumerate(['改形增益，保持旧角度','转角增益，保持新形状']):
        x=[.048,.286][i]
        fig.add_artist(Rectangle((x,.565),.012,.021,transform=fig.transFigure,facecolor=colors[i]))
        text(x+.02,.576,s,11,colors[i],'bold')
    text(.95,.576,'下图为分段位移差，单位 mm',10.8,note,align='right')
    for j,(title,labels,sl,left) in enumerate([
           ('四个计分周期',['5T','6T','7T','8T'],slice(1,5),.075),
           ('各相位的平均推进差',['0°–90°','90°–180°','180°–270°','270°–360°'],slice(5,9),.55)]):
        a=fig.add_axes([left,.154,.398,.307])
        a.set_title(title,loc='left',fontsize=12,color=ink,pad=11,fontweight='bold')
        a.set_axisbelow(True)
        a.grid(axis='y',color='#dce6eb',lw=.7)
        a.axhline(0,color='#748c99',lw=1)
        a.set_xticks(range(4),labels)
        a.set_xlim(-.57,3.57);a.set_ylim(-.094,.179)
        a.set_yticks([-.05,0,.05,.10,.15])
        for sp in a.spines.values():sp.set_visible(False)
        a.tick_params(axis='both',length=0,labelcolor=note,labelsize=10,pad=6)
        for z,values in enumerate((g[sl],h[sl])):
            xx=np.arange(4)+(z-.5)*.405
            a.bar(xx,values,width=.326,color=colors[z])
            for x,y in zip(xx,values):
                a.text(x,y+(.006 if y>=0 else -.006),f'{y:+.3f}',ha='center',va='bottom' if y>=0 else 'top',fontsize=8.4,color=colors[z])
    text(.048,.05,'占比仅对应 R3 到 R4 的这条更新路径。转角增益包括与新形状的交互作用。',10,note)
    fig.savefig(BASE/'figures'/'R_contribution.png')
    plt.close(fig)

if __name__=='__main__':
    import sys
    rows=compare()
    save(rows)
    if '--plot' in sys.argv:plot(rows)
