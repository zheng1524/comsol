"""Inspect excluded N0 exports. No new batch dispatch or status promotion."""
from views import *
DIAG=OUT/'diagnostic'

def diagnostic(label):
    record=rec(label);assert record['name']=='N0' and record['end']==.48
    assert record['batch'][0]==0 and record['frames']==161 and record['trace']['retimed']
    assert record['log_hash']==filehash(WORK/label/'batch.log')
    lines=raw(label)
    v=np.array([float(x.split()[3]) for x in lines if x.startswith('M17 ANGLE ')])
    assert len(v)==4 and np.isfinite(v).all()
    a=analyze(record,diagnostic=True)
    t=track(label)
    g=mesh('N0');fill=g['gauss'][:,:,:5].sum(2)
    low=[];fmax=0.;bounds=[]
    for i,u in enumerate(t['nm']):
        F=np.einsum('eis,qit->eqst',(g['x']+u*1e-6)[g['e']],B,optimize=True)
        J=np.linalg.det(F)
        if J.min()<.15:
            low.append(i*3);fmax=max(fmax,fill[J<.15].max());bounds.extend(np.nonzero(J<.15)[0])
    cells=np.unique(np.asarray(bounds,dtype=int));trace=record['trace']
    score=dict(label=label,dt_ms=record['dt']*1e3,excluded=True,solver_ended_ms=trace['last'][1],
         forward_reduced=[x for x in trace['retimed'] if x[0]<trace['last'][0]],reverse_final=trace['backward_last'],
         endpoint_output_ms=t['data'][-1,0]*1e3,terminal_gradient_per_rad=v[:2],stress_probe=v[2:],probe_max_error=max(abs(v[:2]-v[2:])),
         min_J=a['J_min'],max_J=a['J_max'],min_dense_J=a['min_material'],max_dense_J=a['max_material'],
         low_J_times_ms=low,low_J_cells=cells,max_fill_at_low_J=fmax,initial_centers_mm=g['x'][g['e'][cells]].mean(1),
         impact_pass=a['tests']['impact_margin'],cm_end_mm=t['cm'][-1],transient_3T_4T=np.diff(t['cm'][120::10,0]))
    put(DIAG/(label+'_grid.json'),score)
    log(label,'diagnostic',score)
    return t

def plot(rows,tracks):
    fm.fontManager.addfont(font(12).path)
    mpl.rcParams.update({'font.family':fm.FontProperties(fname=font(12).path).get_name(),'axes.unicode_minus':False,
                         'font.size':10,'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#bed0d9'})
    fig,ax=plt.subplots(2,2,figsize=(12,6.8),dpi=130)
    fig.subplots_adjust(left=.07,right=.97,bottom=.12,top=.78,wspace=.18,hspace=.46)
    fig.suptitle('N17004  /  4T 数值诊断    ·    未进入推进评分',x=.067,y=.964,ha='left',color=INK,weight='bold',size=17)
    t=np.arange(161)*3
    for j,(row,y) in enumerate(zip(rows,tracks)):
        for i,curve in enumerate([y['cm'][:,0]-y['cm'][0,0],y['ratio'],y['J'][:,0],y['J'][:,2]]):
            a=ax.ravel()[i]
            a.plot(t,curve,color=['#345f8a','#cc552e'][j],label=row['name']+'   '+row['desc'],lw=1.75,ls='-' if j==0 else '--')
    for j,(a,title) in enumerate(zip(ax.ravel(),['从静止起的质心 ΔX   /   mm','法向承载   /   倍重','所有积分点的最低 J','材料占比 ≥ 1% 的最低 J'])):
        a.axvspan(240,360,color='#33907d',alpha=.065)
        a.axvline(390,color='#a4624c',ls=':',lw=1.2)
        a.set_title(title,loc='left',size=11,color=INK,pad=8)
        a.set_xlim(240,480);a.set_xticks(np.arange(240,481,30))
        a.grid(True,color='#e2eaee',lw=.65,zorder=0)
        if j>=2:
            a.axhline(.15 if j==2 else .5,color='#c24231',ls=':',lw=1.25)
            a.set_ylim(0,1.08)
    fig.legend(*ax[0,0].get_legend_handles_labels(),ncol=2,bbox_to_anchor=(.055,.91),loc='upper left',frameon=False)
    fig.text(.07,.036,'横轴为 ms。浅绿色为磁场渐启段，竖虚线标记 390 ms。水平虚线分别标记 4T 余量和材料区的下限。',color=NOTE)
    fig.savefig(FIG/'N_diagnostic.png');plt.close(fig)

def draw():
    labels=['N0a4','N0a4y']
    tracks=[diagnostic(label) for label in labels]
    err=abs(tracks[0]['cm']-tracks[1]['cm'])
    put(DIAG/'N_grid_difference.json',dict(max_cm_mm=err.max(0),terminal_mm=err[-1],warning='Only 0 to 4T, no D.'))
    scenes=[]
    for label in labels:
        s=Scene(dict(name='N0',parent=None,validation=label))
        s.name=label;s.desc='指定步长 %g ms'%(rec(label)['dt']*1.e3);scenes.append(s)
    rows=[dict(name=s.name,desc=s.desc) for s in scenes]
    plot(rows,tracks)
    surfaces_view(records('N'),'N').save(FIG/'N_history.png')
    title='N17004    /    2T–4T 同相位数值诊断    ·    位移从静止起算    ·    无 8T 成绩'
    im=render(scenes,130,title,diagnostic=True)
    im.save(FIG/'N_phase.png')
    tmp=LOC/'N_diagnostic.mp4'
    proc=imageio_ffmpeg.write_frames(str(tmp),im.size,fps=12,codec='libx264',quality=8,macro_block_size=2,output_params=['-threads','1','-movflags','+faststart'])
    proc.send(None)
    try:
        for k in range(80,161):proc.send(render(scenes,k,title,diagnostic=True).tobytes())
    finally:proc.close()
    assert tmp.stat().st_size>8000
    tmp.replace(FIG/tmp.name)
if __name__=='__main__':draw()
