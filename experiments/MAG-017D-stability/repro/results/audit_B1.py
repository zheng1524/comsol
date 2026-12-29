"""Reproduce the old MAG-017C B1 audit. No COMSOL run or numerical acceptance decision.
Run python audit_B1.py path/to/experiments/MAG-017C/study/evidence/A8A.npz --out path/to/audit
Columns from Robot17.java. Phase fractions are relative to the old cycle start, not magnetic phase.
Extrema/sample counts use [start,end) except the final end, assigned to cycle 6.
Displacement, sampled increments, ramp and trapezoidal mean include both endpoints.
The low-contact convention follows the old flight screen; it does not certify intersample contact.
"""
import argparse,csv,hashlib,io
from pathlib import Path
import numpy as np
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
SOURCE='9569e9722a60bd44237ead996fe4f1f2afc507cda5f100f49ff972092e6a1456'
def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('archive',type=Path);ap.add_argument('--out',type=Path,default=Path(__file__).resolve().parent)
    arg=ap.parse_args();dest=arg.out;dest.mkdir(parents=True,exist_ok=True)
    buf=arg.archive.read_bytes()
    if hashlib.sha256(buf).hexdigest()!=SOURCE:raise ValueError('Expected original 7e694d5 A8A.npz')
    with np.load(io.BytesIO(buf)) as f:
        data=f['data'];r=f['ratio'];cm=f['cm']
    assert data.shape==(321,22) and np.isfinite(data).all()
    ms=np.arange(321)*3;m=data[:,1];N=data[:,7]
    np.testing.assert_allclose(ms,data[:,0]*1000,atol=1e-6,rtol=0)
    np.testing.assert_allclose(r,N/(9.81*m),atol=1e-10,rtol=0)
    np.testing.assert_allclose(cm,data[:,2:5]*1e3/m[:,None],atol=1e-6,rtol=0)
    np.testing.assert_allclose(m,.0176828,rtol=0,atol=1e-8)
    vy=1e3*data[:,15]/m
    cop=np.divide(1e3*data[:,9],N,out=np.full(len(ms),np.nan),where=r>.01)
    low=np.divide(data[:,8],N,out=np.full(len(ms),np.nan),where=r>.01)
    result=[]
    for j in range(6):
        a=80+40*j;b=a+40;s=slice(a,b+int(j==5));q=a+24
        p=a+np.argmax(r[s]);inc=np.diff(cm[a:b+1,0]);dr=np.diff(r[a:b+1])
        d=dict(turn=j+1,start_ms=ms[a],end_ms=ms[b],advance_mm=inc.sum(),cumulative_backtrack_mm=np.maximum(-inc,0).sum(),
               support_mean_trapezoid_bw=.5*(r[a:b]+r[a+1:b+1]).mean(),support_mean_left_bw=r[a:b].mean(),
               peak_bw=r[p],peak_ms=ms[p],min_bw=r[s].min(),sample_count=len(r[s]),unloaded_samples=int(np.sum(r[s]<=1e-8)),
               max_rise_bw_per_3ms=dr.max(),max_rise_end_ms=ms[a+1+np.argmax(dr)],
               vy_min_mm_s=vy[s].min(),vy_max_mm_s=vy[s].max(),
               t60_ms=ms[q],support_t60_bw=r[q],support_t55_bw=r[q-2],cop_t55_mm=cop[q-2],cop_t60_mm=cop[q],
               lowX_load_share_t55=low[q-2],lowX_load_share_t60=low[q],vy_before_t60_3ms_mm_s=vy[q-1],vy_after_t60_3ms_mm_s=vy[q+1])
        result.append(d)
        if j:assert r[q]>max(r[q-1],r[q+1])
    with (dest/'B1_cycles.csv').open('w',encoding='utf-8-sig',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(result[0]));w.writeheader();w.writerows(result)
    print('S6 mm',cm[-1,0]-cm[80,0],'late 4T average N/mg, left and trapezoid',r[160:320].mean(),.5*(r[160:320]+r[161:321]).mean())
    print('Six peak samples, by half-open window (last includes end)',[round(d['peak_bw'],3) for d in result])
    print('60% of turn, 2..6',[round(d['support_t60_bw'],3) for d in result[1:]])
    mpl.rcParams.update({'font.family':'sans-serif','font.sans-serif':['Noto Sans CJK SC','Noto Sans CJK JP','Microsoft YaHei','PingFang SC','DejaVu Sans'],'axes.unicode_minus':False})
    ink='#14324A';teal='#00796E';red='#C54823';gray='#4D677C';hair='#D9E2E8';blue='#236DA9'
    fig=plt.figure(figsize=(13.5,8.9),dpi=165,facecolor='white')
    def label(x,y,t,s=11,c=ink,b=False,**kwargs):
        fig.text(x,y,t,va='center',fontsize=s,color=c,weight='bold' if b else 'normal',**kwargs)
    label(.045,.958,'MAG-017C    /    B1    /    A8A',12,teal,True)
    label(.955,.958,'旧工况     ·     每圈 120 ms     ·     每 3 ms 一次采样',11,gray,ha='right')
    label(.044,.896,'连续五圈在相同相位出现约四倍自重的支撑力峰值',23,ink,True)
    label(.046,.845,'末四圈的平均支撑力约等于自重，逐圈净推进 3.03–3.20 mm。仅检查这两个指标会漏掉短时载荷峰。',12,gray)
    def axes(pos,xt,yt):
        a=fig.add_axes(pos);a.spines[:].set_visible(False)
        a.set_xticks(xt);a.set_yticks(yt);a.tick_params(colors=gray,axis='both',length=0,pad=7,labelsize=10)
        a.grid(axis='y',color=hair,lw=.7);a.set_axisbelow(True)
        return a
    label(.045,.781,'整机支撑力 / 自重',12,ink,True)
    label(.954,.781,'橙色圆点为第 2–6 圈开始后 72 ms，即该圈的 60%',11,red,ha='right')
    a=axes([.072,.505,.874,.246],np.arange(240,961,120),np.arange(0,9,2))
    a.set_xlim(240,960);a.set_ylim(-.05,9.2)
    for j in range(6):
        lo=240+j*120
        if j%2==0:a.axvspan(lo,lo+120,color='#F3F7F8',zorder=0)
        a.axvline(lo,color=hair,lw=.8)
        a.text(lo+60,8.58,'第 %d 圈'%(j+1),ha='center',va='center',fontsize=10,c=gray)
    a.axhline(1,color='#8DABB8',ls='--',lw=1)
    a.plot(ms[80:],r[80:],color=teal,lw=1.7,zorder=2)
    for j in range(1,6):
        k=80+40*j+24
        a.scatter(ms[k],r[k],c=red,s=45,zorder=4,edgecolor='white',lw=1)
        a.text(ms[k],r[k]+.37,f'{r[k]:.2f}',ha='center',color=red,weight='bold',fontsize=11)
    a.annotate('7.30 倍',xy=(366,r[122]),xytext=(387,6.8),fontsize=11,color=ink,weight='bold',arrowprops=dict(color=ink,arrowstyle='-',lw=1),ha='left')
    label(.51,.451,'旧模型时间（ms）',10,gray,ha='center')
    label(.046,.392,'第 3 圈局部     /     承重中心先向低 X 端迁移',13,ink,True)
    label(.542,.392,'支撑力上升，质心竖直速度随后反向',13,ink,True)
    k=slice(179,189)
    for idx in range(2):
        u=axes([.073+idx*.494,.156,.379,.199],np.arange(537,565,6),[0,25,50,75,100] if idx==0 else [0,1,2,3,4,5])
        u.set_xlim(537,564);u.set_ylim(-1,104) if idx==0 else u.set_ylim(-.05,5.2)
        u.axvspan(546,552,color='#FFF0E8',zorder=0)
        z=cop if idx==0 else r; color=blue if idx==0 else teal
        u.plot(ms[k],z[k],color=color,lw=1.9,marker='o',ms=4)
        for t in (546,549,552):
            v=z[t//3]
            off=((-3,8),(18,11),(8,8))[((t-546)//3)]
            if idx==1:off=((-6,9),(-9,12),(0,8))[(t-546)//3]
            u.annotate(f'{v:.2f}',(t,v),xytext=off,textcoords='offset points',fontsize=10,ha='center',color=color,weight='bold')
        label(.073+idx*.494,.110,'参考 X（mm）' if idx==0 else '支撑力 / 自重',10,color,True)
        label(.452+idx*.494,.110,'时间（ms）',10,gray,ha='right')
    label(.046,.071,'549–555 ms，质心竖直速度从 −93.5 变为 +23.2 mm/s。浅橙区为 546–552 ms。承重中心按未变形坐标计算。',11,gray)
    label(.046,.035,'数据来自 B1 的旧仿真。采样峰值可能低于真实峰值，不能据此确认帧间离地、B2 缩步原因或新工况下的表现。',10,gray)
    fig.savefig(dest/'B1_contact.png',dpi=165)
    plt.close(fig)
if __name__=='__main__':main()
