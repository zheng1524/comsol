"""Post-selection shape attribution. Never imported during search or differentiation."""
import csv,json,sys,subprocess,time
import numpy as np
from mapping import ROOT,OUT,put,SEEDS,zero,bay,DIMS,xyzgrid
from boundary import refskin,skin,component_xyz,lin
from trials import qload
import audit_shapes as audit

def write_csv(name,rows):
    with (OUT/name).open('w',encoding='utf-8-sig',newline='') as f:
        w=csv.DictWriter(f,list(rows[0]),lineterminator='\n')
        w.writeheader()
        w.writerows(rows)

def motion_bounds(name,q):
    g=SEEDS[name]
    p=zero(g)
    ref=refskin(name,.31)[0]
    def peak(v):
        return np.linalg.norm(v,axis=1).max()
    a=peak(skin(g,ref,q['body'])-skin(g,ref,p['body']))
    v=xyzgrid([lin(0,1,.005),[-1,1],[-1,1]])
    b,c=[peak(component_xyz(g,i,q[k],v)-component_xyz(g,i,p[k],v)) for i,k in enumerate(('plus','minus'))]
    cent,Q,_=bay(g,q['pose'])
    corners=xyzgrid([[-1,1]]*3)*DIMS/2
    d=peak(q['pose'][:3]+corners@(Q-np.eye(3)).T)
    return dict(all=max(a,b,c,d),envelope=a,plus=b,minus=c)

def areas(g,s):
    _,_,w,_,tag=audit.sample(g,s)
    return {k:w[tag==k].sum()/w.sum() for k in np.unique(tag)}

def run():
    start=time.perf_counter()
    assert (OUT/'chosen.json').is_file()
    table=[]
    for name,count in [('U0',3),('H12p',1)]:
        g=SEEDS[name]
        zs=audit.compare(name,zero(g))
        area=areas(g,1.1)
        for i in range(1,count+1):
            tag=f'{name}_{i}'
            print('audit',tag,flush=True)
            path=OUT/'designs'/f'{tag}.json'
            q=qload(path)
            bounds=motion_bounds(name,q)
            ref=json.loads(subprocess.check_output([sys.executable,str(ROOT/'audit_shapes.py'),name,str(path)]))
            dense=audit.compare(name,q,spacing=.78)
            put(OUT/'audit'/f'{tag}.json',dict(cli_1p1=ref,denser_0p78=dense,zero=zs,area=area,bound_mm=bounds))
            for k in bounds:
                a,b,z=[t if k=='all' else t['within_part'][k] for t in (ref,dense,zs)]
                cov=ref['area_coverage']
                frac=cov[k] if k!='all' else min(1.,sum(area[h]*cov[h] for h in area))
                m='rms_after_pose_mm'
                r='rms_outside_old_modes_mm'
                spread=max(abs(a[m]-b[m]),abs(a[r]-b[r]))
                floor=max(1.e-6,10*z[m],3*spread)
                note=('coverage' if frac<.95 else 'range' if bounds[k]>.55 else
                      'noise' if min(a[m],a[r])<=floor else 'ok')
                table.append(dict(tag=tag,part=k,rms_mm=a[m],outside_mm=a[r],
                    ratio=a['outside_rms_ratio'] if note=='ok' else '',coverage=frac,zero_mm=z[m],
                    resampling_change_mm=spread,floor_mm=floor,peak_correspondence_mm=bounds[k],interpret=note))
    write_csv('residuals.csv',table)
    put(OUT/'audit/time.json',dict(wall_s=time.perf_counter()-start))
if __name__=='__main__':run()
