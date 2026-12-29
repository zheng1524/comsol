"""Compare audited trajectories on common axes. Run summarize.py first."""
import argparse,csv,json
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from timing import rig_id, NFRAMES, START, LAST, FRAMES_PER_CYCLE as FPC, SAMPLE_MS, PERIOD_MS

ROOT=Path(__file__).resolve().parent
EDGES=np.arange(START,LAST+1,FPC)*SAMPLE_MS
MS=np.arange(START,LAST+1)*SAMPLE_MS


def table(p):
    with p.open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))


def trajectory(path,row,cycles):
    r=path/row['code']
    if json.loads((r/'status.json').read_text())['state']!='AUDITED' or row['fixture_id']!=rig_id():
        raise ValueError('Status or fixture changed. Regenerate the summary.')
    def values(file,fields):
        records=table(r/file)
        a=np.array([[float(q[k]) for k in ['t_s',*fields]] for q in records])
        if not np.isfinite(a).all():raise ValueError('invalid time series')
        np.testing.assert_allclose(a[:,0]*1000,np.arange(NFRAMES)*SAMPLE_MS,atol=1e-5,rtol=0)
        return a[START:,1:]
    x=values('trace.csv',['X_mm'])[:,0]
    x=x-x[0]
    tq=values('torque.csv',['direct_sum_mNm','gradient_sum_mNm'])
    c=[v for v in cycles if v['code']==row['code']]
    if [int(z['cycle']) for z in c]!=list(range(1,7)):raise ValueError('missing cycle')
    np.testing.assert_allclose(np.diff(x[::FPC]),[float(v['dx_mm']) for v in c],atol=1e-7,rtol=0)
    np.testing.assert_allclose(x[-1],float(row['S6_mm']),atol=1e-7,rtol=0)
    data=json.loads((r/'motion.json').read_text(encoding='utf-8-sig'))['cycles']
    y=np.array([v['contact_trace']['cop_ref_X_mm'] for v in data],dtype=float)
    if y.shape!=(6,FPC+1) or np.isinf(y).any():raise ValueError('contact trace layout')
    np.testing.assert_allclose(y[1:,0],y[:-1,-1],equal_nan=True)
    return x,np.r_[y[:,:-1].ravel(),y[-1,-1]],tq


def plot(report,runs):
    rows=table(report/'summary.csv');cycles=table(report/'cycles.csv')
    if len(rows)!=7 or len(set(r['code'] for r in rows))!=7:raise ValueError('expected seven rows')
    obs={r['code']:trajectory(runs,r,cycles) for r in rows if r['state']=='AUDITED'}
    ink='#16364a';teal='#007a6c';blue='#326b9b';rust='#c15b28';gray='#617583'
    fig,axes=plt.subplots(7,3,figsize=(15,10.3),sharex=True,sharey='col')
    fig.subplots_adjust(top=.846,left=.153,right=.975,bottom=.11,hspace=.22,wspace=.15)
    fig.text(.028,.95,'Fixed sphere   /   Six driven turns',fontsize=21,color=ink,weight='bold')
    fig.text(.028,.913,'400 rpm    |    Static preload ends at 300 ms    |    Each interval is one 150 ms turn    |    Samples every 1 ms',color=gray,fontsize=11)
    fig.text(.97,.95,f'{len(obs)} / 7 audited',ha='right',fontsize=14,color=teal,weight='bold')
    for a,label in zip(axes[0],['CM advance from 300 ms   (mm)','Support center, reference X   (mm)','Pitch torque about CM   (mN·m)']):
        a.set_title(label,fontsize=11,color=ink,weight='bold',pad=14)
    for n,r in enumerate(rows):
        key=r['code'];line=axes[n];pos=line[0].get_position();cy=(pos.y0+pos.y1)/2
        fig.text(.028,cy+.008,key,color=ink,weight='bold',fontsize=14)
        tag=r['state'] if key not in obs else r['status']+' / '+r['newton']
        fig.text(.028,cy-.014,tag,color=gray,fontsize=8)
        for j,a in enumerate(line):
            a.spines[:].set_visible(False);a.tick_params(length=0,pad=4,labelsize=8,colors=gray)
            a.set_xticks(EDGES);a.set_xlim(300,1200)
            a.grid(axis='x',color='#d5dfe5',lw=.8)
            a.set_facecolor('#f6f9fb')
            if n==6:a.set_xlabel('Time (ms)',color=gray,fontsize=9)
            if key not in obs:
                a.tick_params(labelleft=False)
                a.text(.5,.5,'No audited data',ha='center',va='center',color='#8495a0',fontsize=9,transform=a.transAxes)
        if key not in obs:continue
        x,y,tq=obs[key]
        for j in (0,2):line[j].axhline(0,color='#b8c8d3',lw=.8)
        line[0].plot(MS,x,color=teal,lw=1.55)
        line[0].plot(EDGES,x[::FPC],'.',color=teal,ms=4)
        line[1].plot(MS,y,'.',color=blue,ms=2.4)
        line[1].set_ylim(-4,104);line[1].set_yticks([0,50,100])
        line[2].plot(MS,tq[:,0],color=teal,lw=1.2)
        line[2].plot(MS,tq[:,1],color=rust,lw=1.2)
    fig.text(.028,.034,'Support gaps indicate load ≤1% of weight. Shared vertical scales within each column.',fontsize=10,color=gray)
    fig.text(.693,.034,'—  Direct torque',color=teal,fontsize=11,weight='bold')
    fig.text(.825,.034,'—  Gradient torque',color=rust,fontsize=11,weight='bold')
    fig.savefig(report/'motion.png',dpi=165,facecolor='white');plt.close(fig)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--runs',type=Path,default=ROOT/'local/runs')
    p.add_argument('--report',type=Path,default=ROOT/'local/report')
    args=p.parse_args()
    plot(args.report,args.runs)
