"""Real deformed shell samples, first and last cycles, aligned by motor angle. No interpolation in time."""
from pathlib import Path
import numpy as np, csv, json, hashlib
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from motion_screen import _markers
from timing import NFRAMES, START, FRAMES_PER_CYCLE as FPC, SAMPLE_MS, rig_id
ROOT=Path(__file__).resolve().parent
def extract(d, dest):
    status=json.loads((d/'status.json').read_text(encoding='utf-8-sig'))
    m=json.loads((d/'manifest.json').read_text(encoding='utf-8-sig'))
    buf=(d/'batch.log').read_bytes()
    if (m['fixture_id']!=rig_id() or status['state']!='AUDITED' or
        hashlib.sha256(buf).hexdigest()!=status['log_sha'] or
        hashlib.sha256((d/'audit_mesh.npz').read_bytes()).hexdigest()!=m['sha_audit_mesh']):
        raise ValueError('unverified run')
    with np.load(d/'audit_mesh.npz',allow_pickle=False) as f:g=dict(f)
    raw=np.stack([np.fromstring(row[9:].decode('ascii'),sep=' ') for row in buf.splitlines() if row.startswith(b'M17 NODE ')])
    np.testing.assert_array_equal(raw[:,0],np.arange(NFRAMES))
    u=raw[:,1:].reshape(NFRAMES,3,-1).transpose(0,2,1)*1.e-6
    p=g['shell_markers_mm']
    track=_markers(g,p,u)
    lo,hi=np.quantile(p[:,0],[.10,.90])
    indices=[p[:,0]<=lo,p[:,0]>=hi]
    ends=np.array([_markers(g,p[i],u)(0,NFRAMES).mean(1) for i in indices])
    table=np.c_[np.arange(NFRAMES)*SAMPLE_MS,ends[0],ends[1]]
    np.savetxt(dest/(d.name+'_ends.csv'),table,delimiter=',',header='t_ms,lowX_mm,lowY_mm,lowZ_mm,highX_mm,highY_mm,highZ_mm',comments='')
    steps=[0,37,75,112,150]  # actual 0, 88.8, 180, 268.8, 360 degrees
    frames=[START+i+cycle*FPC for cycle in (0,5) for i in steps]
    q={i:track(i,i+1)[0] for i in frames}
    floor=min(-1.,min(v[:,1].min() for v in q.values())-1)
    ceiling=max(20.,max(v[:,1].max() for v in q.values())+1)
    left=min(0.,min(v[:,0].min() for v in q.values())-1)
    right=max(100.,max(v[:,0].max() for v in q.values())+1)
    ink='#143451';colors=['#008479','#c14f23']
    fig,axes=plt.subplots(5,2,figsize=(13,10),sharex=True,sharey=True)
    fig.subplots_adjust(left=.10,right=.98,bottom=.085,top=.87,wspace=.09,hspace=.31)
    fig.text(.035,.951,d.name+'    |    Shell motion in the fixed frame',weight='bold',fontsize=19,color=ink)
    fig.text(.035,.919,'Side projection of shell samples.   Dots track the same low-X and high-X end regions.   Dashed line at the fixture center.',fontsize=10,color=ink)
    for j in range(2):
        axes[0,j].set_title(['First turn','Sixth turn'][j],pad=8,color=ink,weight='bold')
        for k,n in enumerate(steps):
            i=frames[5*j+k];a=axes[k,j];pos=q[i]
            a.set_xlim(left,right);a.set_ylim(floor,ceiling);a.set_aspect('equal',adjustable='box')
            a.axhline(0,color=ink,linewidth=.8);a.axvline(50,color='#77909c',lw=.7,ls='--')
            a.scatter(pos[:,0],pos[:,1],s=.4,c='#4a6d86',alpha=.16,linewidths=0)
            a.scatter(ends[:,i,0],ends[:,i,1],s=22,c=colors,lw=0)
            a.text(.995,1.01,f'{i*SAMPLE_MS} ms',fontsize=8,color=ink,ha='right',transform=a.transAxes)
            a.tick_params(labelsize=7,length=2,colors=ink)
            if j==0:a.set_ylabel(f'{n*360/FPC:g}°',rotation=0,labelpad=22,va='center',weight='bold',color=ink)
            if k==4:a.set_xlabel('X (mm)',fontsize=9,color=ink)
            for t in a.spines.values():t.set_visible(False)
    fig.text(.035,.017,'Rows show actual sampled motor angles from start of each turn.  Y in mm.  Surface points are projected from 3D and do not mark ground contact.',fontsize=9,color=ink)
    fig.savefig(dest/(d.name+'_phases.png'),dpi=155);plt.close(fig)
if __name__=='__main__':
    out=ROOT/'local/report'
    with (out/'summary.csv').open(encoding='utf-8-sig') as f:
        for r in csv.DictReader(f):
            if r['state']=='AUDITED':extract(ROOT/'local/runs'/r['code'],out)
