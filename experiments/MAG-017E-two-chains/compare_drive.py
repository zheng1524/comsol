"""Postprocess only. Phase, displacement, measured force and local field diagnostics."""
from paths_e import *
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
REF=S/'reference'
INK='#132e43';RED='#bf4928';GREEN='#007768';MUTED='#536d7c';BLUE='#235c9a'
NAMES=[c+'0' for c in 'BCDNGRH']
def theme():
    plt.rcParams.update({'font.family':'sans-serif','font.sans-serif':['Microsoft YaHei','Noto Sans CJK SC','DejaVu Sans'],
        'axes.unicode_minus':False,'font.size':10,'axes.titleweight':'bold','axes.titlepad':10,
        'axes.spines.right':False,'axes.spines.top':False,'axes.edgecolor':'#c2d0d6','axes.labelcolor':MUTED,
        'xtick.color':MUTED,'ytick.color':INK,'text.color':INK,'axes.titlecolor':INK,'savefig.facecolor':'white'})
def integ(v):
    return float((v[:-1]+v[1:]).sum()/2)
def read(p):
    return np.genfromtxt(p,delimiter=',',names=True)
def calc_phase():
    from sphere import field,drive,source
    assert np.allclose(source()*1000,[50,-95,0])
    rows=[];field_stats=[]
    for n in NAMES:
        dat=read(SCREEN/'signals'/(n+'.csv'))
        assert np.array_equal(dat['ms'],np.arange(1201))
        pos=np.column_stack([dat[k+'_mm'] for k in 'XYZ'])*.001
        b,g=field(pos,drive(dat['ms']/1000))
        mag=np.linalg.norm(b,axis=1)
        # Reference point only. Field Jacobian is in T/m, numerically mT/mm.
        slope=np.linalg.norm(g[:,:,0],axis=1)
        approx=slope*np.abs(pos[:,0]-pos[300,0])/mag
        field_stats.append(dict(name=n,x0_mm=pos[300,0]*1e3,x1_mm=pos[1200,0]*1e3,
            X375_minus_X300_mm=dat['X_mm'][375]-dat['X_mm'][300],
            min_ref_field_mT=min(mag[300:])*1e3,max_ref_field_mT=max(mag[300:])*1e3,
            max_ref_x_slope_mT_per_mm=max(slope[300:]),max_first_q3_rel_scale=max(approx[375:413]),
            max_six_turn_rel_scale=max(approx[300:]),max_first_last_same_phase_rel_diff=max(
            np.linalg.norm(b[1050:1201]-b[300:451],axis=1)/mag[300:451])))
        segments=table(SCREEN/'signals'/(n+'_segments.csv'))
        for i,r in enumerate(x for x in segments if x['segment']=='quarter'):
            a,j=int(r['start_ms']),int(r['end_ms'])
            q=slice(a,j+1)
            rec=dict(name=n,turn=i//4+1,quarter=i%4+1,start_ms=a,end_ms=j,
                dx_mm=float(r['dx_mm']),low_dx_mm=float(r['low_dx_mm']),high_dx_mm=float(r['high_dx_mm']),
                core1_x_mNs=integ(dat['F1x_N'][q]),core2_x_mNs=integ(dat['F2x_N'][q]),
                battery_x_mNs=float(r['battery_x_mNs']),magnetic_x_mNs=float(r['magnetic_mNs']),
                ground_x_mNs=float(r['friction_mNs']),low_share=float(r['low_support']),
                cop_start_mm=float(r['cop_start']),cop_end_mm=float(r['cop_end']))
            assert a==300+150*(i//4)+[0,37,75,112][i%4]
            assert abs(dat['X_mm'][j]-dat['X_mm'][a]-rec['dx_mm'])<2.e-7
            for key,k in [('low_dx_mm','lowX_mm'),('high_dx_mm','highX_mm')]:
                assert abs(dat[k][j]-dat[k][a]-rec[key])<2.e-7
            assert abs(sum(rec[k] for k in ('core1_x_mNs','core2_x_mNs','battery_x_mNs'))-rec['magnetic_x_mNs'])<2.e-5
            assert abs(integ(dat['frX_N'][q])-rec['ground_x_mNs'])<1.e-6
            rows.append(rec)
    q3=[r for r in rows if r['quarter']==3]
    assert len(q3)==42 and all(max(r['dx_mm'],r['low_dx_mm'],r['high_dx_mm'])<0 for r in q3)
    assert {r['name'] for r in q3 if r['magnetic_x_mNs']>0}=={'C0','D0'}
    assert sum(r['magnetic_x_mNs']>0 for r in q3)==12
    csv_file(REF/'seven_phase.csv',rows)
    csv_file(REF/'field_at_com.csv',field_stats)
    return rows
def grid(ax,d,labels,fmt,vlim,reverse=False):
    c=LinearSegmentedColormap.from_list('signed',[RED,'#fbfcfa',GREEN])
    ax.imshow(d,cmap=c.reversed() if reverse else c,vmin=-vlim,vmax=vlim,aspect='auto')
    ax.set_xticks(range(len(labels)),labels,fontsize=10)
    ax.xaxis.tick_top()
    ax.set_yticks(range(len(NAMES)),NAMES,fontweight='bold')
    ax.tick_params(length=0,pad=6)
    for s in ax.spines.values():s.set_visible(False)
    for (i,j),v in np.ndenumerate(d):
        ax.text(j,i,fmt.format(v),ha='center',va='center',fontweight='bold' if j==2 else 'normal',
             color='white' if abs(v/vlim)>.60 else INK,fontsize=11)
def phases(rows):
    theme()
    arr=lambda k:np.array([x[k] for x in rows]).reshape(7,6,4)
    fig=plt.figure(figsize=(12.0,7.7))
    fig.text(.045,.94,'同一磁极相位，七个初形都在后退',weight='bold',size=19)
    fig.text(.045,.893,'每格为六圈均值　｜　左图为整机质心位移，右图拆开第三段的水平冲量。绿色朝前，红色朝后。',color=MUTED,size=11)
    ax=fig.add_axes([.075,.414,.386,.351]);b=fig.add_axes([.552,.414,.406,.351])
    fig.text(.047,.831,'A   圈内分段位移  /  mm',weight='bold',size=12)
    fig.text(.525,.831,'B   第三段水平冲量  /  mN·s',weight='bold',size=12)
    grid(ax,arr('dx_mm').mean(1),['0–37 ms','37–75','75–112','112–150'],'{:+.3f}',.27)
    ax.add_patch(plt.Rectangle((1.5,-.49),1,6.98,facecolor='none',edgecolor=INK,lw=1.7,clip_on=False))
    vals=np.column_stack([arr(k).mean(1)[:,2] for k in ['core1_x_mNs','core2_x_mNs','magnetic_x_mNs','ground_x_mNs']])
    grid(b,vals,['芯 1','芯 2','磁力合计','地面摩擦'],'{:+.3f}',1.)
    fig.text(.047,.352,'C   H0 第六圈，两端与质心在第三段同步后移',weight='bold',size=12)
    ax=fig.add_axes([.083,.117,.564,.18])
    h=read(SCREEN/'signals'/'H0.csv')[1050:]
    ax.axvspan(75,112,fc='#ffeadc',zorder=0)
    ax.axhline(0,color='#95aab4',lw=.75)
    for key,label,col in [('lowX_mm','低 X 端',BLUE),('X_mm','质心',INK),('highX_mm','高 X 端',GREEN)]:
        ax.plot(np.arange(151),h[key]-h[key][0],label=label,c=col,lw=2.2 if key=='X_mm' else 1.6)
    ax.set_ylabel('相对圈首  /  mm');ax.set_xlim(0,150);ax.set_xticks([0,37,75,112,150]);ax.set_xlabel('本圈时间  /  ms')
    ax.legend(loc='lower left',ncol=3,frameon=False,fontsize=9,columnspacing=.9,handlelength=1.5)
    fig.text(.692,.277,'42 / 42 次',color=RED,size=16,weight='bold')
    fig.text(.692,.221,'两端标记与质心在第三段均后移。',size=10.5)
    fig.text(.692,.162,'C0、D0 共 12 次磁冲量朝前。',size=10.5)
    fig.text(.692,.111,'冲量改变动量，位移还取决于\n进入该段时的速度和段内受力次序。',size=10,color=MUTED,va='top')
    fig.text(.045,.018,'每段取实际导出帧。磁力合计含两芯与电池。端部标记不等于瞬时接触点，不能据此直接判定接触面滑动。',color=MUTED,size=9)
    fig.savefig(REF/'phase.png',dpi=160);plt.close(fig)
if __name__=='__main__':
    phases(calc_phase())
