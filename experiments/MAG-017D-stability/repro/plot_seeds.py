"""Reproduce the seven MAG-017D input views from MAG-017A/preserved. No solver."""
import argparse, hashlib, csv, json
from pathlib import Path
import numpy as np
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, Polygon
from scipy.spatial.transform import Rotation
from scipy.spatial import ConvexHull

CASES=[
 ('B0','B05_paired','B05','配对磁向'),
 ('C0','B05_common','B05','同形换磁向'),
 ('D0','B03_common','B03','两芯间距大'),
 ('N0','N17004_common','N17004','双芯偏前'),
 ('G0','N17007_common','N17007','双芯偏侧'),
 ('R0','R2_corrected_native','R2_corrected','电池在电路板后方'),
 ('H0','H02_native','S03','电池在电路板前方')]
ink='#173245';muted='#526b7c';grid='#cfdfe4';c1='#007968';c2='#c3522d';pcb='#58728d';gold='#da9f37'
mpl.rcParams.update({'font.family':'sans-serif','font.sans-serif':['Noto Sans CJK SC','Noto Sans CJK JP','Microsoft YaHei','PingFang SC','DejaVu Sans'],'axes.unicode_minus':False,'font.size':11})

def load_inputs(root):
    with (root/'plan_all.csv').open(encoding='utf-8-sig',newline='') as f:rows=list(csv.DictReader(f))
    for code,rid,label,feature in CASES:
        r,=[q for q in rows if q['run_id']==rid]
        if label!=r['id']:raise ValueError(rid)
        file=root/'inputs'/label
        with np.load(file.with_suffix('.npz'),allow_pickle=False) as f:a=f['a']
        rec=json.loads(file.with_suffix('.json').read_text(encoding='utf-8-sig'))
        if a.shape!=(3,205,41,53) or [hashlib.sha256(np.ascontiguousarray(v).tobytes()).hexdigest() for v in a]!=rec['hashes']:raise ValueError(label)
        pose=dict(rec['pose'],angles=[float(r['angle1_deg']),float(r['angle2_deg'])])
        key=hashlib.sha256(json.dumps([rec['key'],pose],sort_keys=True).encode()).hexdigest()
        if rec['key']!=r['geometry_key'] or key!=r['input_id']:raise ValueError(rid+' binding')
        cm=np.array([np.argwhere(v>0).mean(0)*.5+[-1,.2,-13] for v in a[1:]])
        if int(np.argmin(cm[:,0]))+1!=int(r['low_X_core']):raise ValueError(rid+' ordering')
        yield code,label,feature,pose,cm,a

def render(root,out):
    fig=plt.figure(figsize=(16,14.30),facecolor='white')
    def tx(x,y,s,size=11,c=ink,b=False,ha='left'):
        fig.text(x,y,s,ha=ha,va='center',color=c,fontsize=size,weight='bold' if b else 'normal')
    def bar(x,y,w,h,c):
        fig.add_artist(Rectangle((x,y),w,h,fc=c,ec='none',transform=fig.transFigure,zorder=-2))
    def rule(y):bar(.032,y,.936,.0008,grid)
    tx(.033,.968,'MAG-017D    /    统一磁场初筛',12,c1,True)
    tx(.966,.968,'C 方案     ·     400 rpm     ·     球心距运动面 95 mm',11,muted,False,'right')
    tx(.031,.919,'六种初始形态与一组同形对照',23,ink,True)
    tx(.033,.879,'B0 和 C0 共用同一套几何与负载布局，仅改变两块磁芯的充磁方向。',12,muted)
    for x,s,c in [(.615,'磁芯 1',c1),(.706,'磁芯 2',c2),(.799,'电池',gold),(.88,'电路板',pcb)]:
        bar(x,.874,.009,.011,c);tx(x+.014,.879,s,11,ink)
    rule(.849)
    left=.192;right=.543;wid=.323
    tx(.036,.822,'编号与构型',12,ink,True)
    tx(left,.822,'侧视   X–Y',12,ink,True)
    tx(left+wid,.822,'白箭头表示充磁方向',10,muted,False,'right')
    tx(right,.822,'俯视   X–Z',12,ink,True)
    tx(right+wid,.822,'前进方向  +X  →',10,muted,False,'right')
    tx(.925,.822,'充磁角',12,ink,True,'center')
    for x in (left,right):
        for t in (0,25,50,75,100):
            tx(x+wid*t/100,.795,str(t) if t<100 else '100 mm',9,c1 if t==50 else muted,t==50,'right' if t==100 else 'left' if t==0 else 'center')
    top=.782;step=.098
    bar(.032,top-2*step,.936,2*step,'#eff8f6')
    bar(.032,top-2*step,.003,2*step,c1)
    rule(top)
    X=np.arange(205)*.5-1;Y=np.arange(41)*.5+.2;Z=np.arange(53)*.5-13
    for j,(code,label,feature,pose,cm,a) in enumerate(load_inputs(root)):
        y=top-(j+.5)*step
        tx(.043,y+.012,code,14,c1 if j<2 else ink,True)
        tx(.079,y+.012,label,12.3,ink,True)
        tx(.079,y-.015,feature,10.2,muted)
        for n,col in enumerate((c1,c2)):
            tx(.925,y+.016-n*.032,f"{pose['angles'][n]:+.2f}°".replace('-','−'),11.5,col,True,'center')
        theta=np.arange(128)*np.pi/64
        aa,bb=pose['tilt_deg']
        rot=Rotation.from_rotvec(np.deg2rad([aa,0,bb])).as_matrix()
        battery=np.vstack([np.c_[5*np.cos(theta),np.full_like(theta,t),5*np.sin(theta)] for t in [-1.25,1.25]])@rot.T+np.array(pose['Q'][0])+[0,1.2,0]
        pc=np.array(pose['Q'][1])+[0,1.2,0]
        for k,x in enumerate((left,right)):
            height=wid*16/14.30*.261
            ax=fig.add_axes([x,y-height/2,wid,height])
            ax.set_xlim(0,100);ax.set_ylim(-.45,20) if not k else ax.set_ylim(-13,13)
            ax.set_aspect('equal');ax.axis('off')
            if k:ax.axhline(0,c=muted,alpha=.45,ls=(0,(3,3)),lw=.7,zorder=3)
            else:ax.axhline(0,c=muted,lw=.85)
            for jx in (0,25,75,100):
                ax.axvline(jx,lw=.65,c='#c3d4dc',ls=(0,(1,4)),zorder=0)
            for n,(color,edge) in enumerate([('#dae6ec','#607e91'),(c1,'#006657'),(c2,'#ab4626')]):
                proj=a[n].max(axis=2-k).T
                ax.contourf(X,(Y,Z)[k],proj,levels=[0,100],colors=[color],zorder=1+n*.1)
                ax.contour(X,(Y,Z)[k],proj,levels=[0],colors=[edge],linewidths=.75,zorder=1+n*.1)
            coord=k+1
            b=battery[:,[0,coord]]
            ax.add_patch(Polygon(b[ConvexHull(b).vertices],fc=gold,ec='#996314',lw=.7,zorder=2))
            dy=(4,13)[k]
            ax.add_patch(Rectangle((pc[0]-9,pc[coord]-dy/2),18,dy,fc=pcb,ec='#3d546e',lw=.7,zorder=2))
            ax.axvline(50,c='#27635e',lw=1,alpha=.85,ls=(0,(3,3)),zorder=3.1)
            if not k:
                for p,deg in zip(cm[:,:2],pose['angles']):
                    t=np.deg2rad(deg)
                    d=np.array([np.cos(t),np.sin(t)])*2.65
                    ax.annotate('',xy=p+d,xytext=p-d,zorder=4,arrowprops=dict(arrowstyle='-|>',mutation_scale=10.2,lw=1.75,color='white',shrinkA=0,shrinkB=0))
        rule(top-(j+1)*step)
    tx(.033,.065,'各图等比例。竖虚线为统一工装的 X = 50 mm 基准，俯视横虚线为 Z = 0。充磁角从 +X 向 +Y 为正，颜色按实体芯号区分。',10.4,muted)
    tx(.033,.031,'数据源    MAG-017A  /  preserved  /  plan_all.csv 与 inputs     ·     S03 对应 H02_native     ·     附加的同形对照为 B05_common',10,muted)
    tx(.965,.031,'初始几何投影    /    未施加形变',10,c1,True,'right')
    fig.savefig(out,dpi=180)
    plt.close(fig)

if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--preserved',type=Path,required=True)
    ap.add_argument('--out',type=Path,required=True)
    args=ap.parse_args()
    render(args.preserved,args.out)
