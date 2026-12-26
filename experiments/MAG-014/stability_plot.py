"""Joint time axis for exported J, support and internal step reductions."""
from plots import plt, finish, coral, teal, ink, muted, np
from jacobian14 import QDIR
from diagnostics import table
import csv
import json

def records(path):
    with path.open(encoding='utf8') as f:
        return list(csv.DictReader(f))

def read_history():
    joined=[]
    for r in records(QDIR/'solver_steps.csv'):
        if not r['id'].startswith('recheck_') or r.get('completed')!='True':
            continue
        p=QDIR/(r['id']+'_jacobian.csv')
        if not p.exists():
            continue
        series=records(p)
        time=np.array([float(q['ms']) for q in series])
        if len(time)!=321:
            continue
        reductions=[]
        for t,dt in zip(json.loads(r['reduced_at_ms']),json.loads(r['reduced_dt_ms']),strict=True):
            i=int(abs(time-t).argmin())
            q=series[i]
            reductions.append(dict(case=r['tag'],logged_ms=t,phase_ms=round(t%120,5),step_ms=dt,
                sample_ms=round(time[i],7),offset_ms=round(time[i]-t,7),
                support=float(q['support']),min_J=float(q['min_J']),min_dense_J=float(q['min_dense_J']),
                cell=int(q['e']),gp=int(q['gp'])))
        joined.append((r['tag'],time,series,reductions))
    return joined

def draw_stability():
    data=read_history()
    if len(data)!=2:
        return
    red=[q for _,_,_,items in data for q in items]
    table('comsol/landing/reduced_steps',red)
    f,ax=plt.subplots(3,2,figsize=(13.25,7.65),height_ratios=[1,1,.72],
                     sharex=True,sharey='row',layout='constrained')
    for j,(case,t,series,events) in enumerate(data):
        a,b,c=ax[:,j]
        for h in (a,b,c):
            h.axvspan(480,960,color='#eef6f8',zorder=-4)
            h.set_xticks(range(0,961,120))
            h.set_xlim(0,960)
            h.grid()
        a.set_title(['019','019 A'][j],loc='left',weight='bold')
        a.plot(t,[float(q['min_dense_J']) for q in series],label='材料占比 ≥ 1% 的点',color=teal,lw=1.45)
        a.plot(t,[float(q['min_J']) for q in series],label='全域',color=ink,lw=1.25)
        a.axhline(0,color=muted,ls=':',lw=.8)
        a.set_ylim(top=1.27)
        a.legend(ncol=2,loc='upper center',fontsize=9)
        b.plot(t,[float(q['support']) for q in series],color=ink,lw=1.15)
        b.axhline(1,color=muted,ls='--',lw=.8)
        b.set_ylim(bottom=0)
        ts=[q['logged_ms'] for q in events]
        dt=[q['step_ms'] for q in events]
        for h in (a,b):
            for x in ts:
                h.axvline(x,color=coral,alpha=.20,lw=1,zorder=-1)
        c.set_yscale('log',base=2)
        c.axhline(1,color=ink,lw=1)
        c.vlines(ts,dt,1,color=coral,lw=.9)
        c.scatter(ts,dt,color=coral,s=14,zorder=3)
        c.set_xlabel('时间 (ms)     浅蓝区域为计分窗')
    low=min([e['step_ms'] for e in red]+[.25])
    ticks=2.**np.arange(0,int(np.floor(np.log2(low)))-1,-1)
    if len(ticks)>6:
        ticks=ticks[::2]
    c.set_yticks(ticks,labels=[f'{k:g}' for k in ticks])
    c.set_ylim(low*.78,1.28)
    for h,label in zip(ax[:,0],['最小行列式 J','支撑力 / 重力','内部步长 (ms)']):
        h.set_ylabel(label)
    finish(f,'stability','整程数值复核    /    每 3 ms 输出一次形变与承载，红色标出缩步时刻')

if __name__=='__main__':
    draw_stability()
