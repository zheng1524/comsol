"""Preselection only. No adjoints. A screening job never supplies a formal metric."""
from geometry import *
from measure import Grid,run_forward,reactions,arrays,STRIDE
from concurrent.futures import ThreadPoolExecutor
from threading import Lock
from copy import deepcopy
import traceback
HOME=OUT/'screen'
BOOK=HOME/'charges.json'
LOCK=Lock()
def preflight(name):
    d,a,r=restore(name)
    m=Grid(d,.52,a)
    R=rotation(d)
    # Fit from the rest pose; magnetic axis is body-relative, not the body's up marker.
    local=m.local[0];back=local@R.T+m.R0[0,0]
    spin=R@Rotation.from_rotvec([0.,.93,0.]).as_matrix()
    axis=R[:,1]
    p=m.P-np.array(d['Q'][0])
    h=p@spin
    hh=np.hypot(h[:,0],h[:,2])-5;v=abs(h[:,1])-1.25
    sd=np.hypot(hh.clip(0),v.clip(0))+np.minimum(np.maximum(hh,v),0)
    err=abs(sd-rigid(m.P,d)[0]).max()
    I=lambda A:(A*m.Is[0])@A.T
    e=dict(id=name,model=S['model'],key=r['key'],tilt=d['tilt_deg'],axis=axis,preload_extension_mm=abs(back-m.x0).max(),
        rest_roll_rad=np.arctan2(m.R0[1,5,1],m.R0[1,4,1]),spin_sdf_mm=err,
        spin_axis=abs(spin[:,1]-axis).max(),spin_inertia=abs(I(R)-I(spin)).max(),points=len(m.P),area='initial only')
    assert max(e[k] for k in ['preload_extension_mm','rest_roll_rad','spin_sdf_mm','spin_axis','spin_inertia'])<1e-8
    put(HOME/(name+'_assembly.json'),e)
    return m
def reserve(name,k):
    with LOCK:
        b=read(BOOK);t=time.time()
        if len(b['attempts'])>=8 or t-b['epoch']>720:return False
        assert name not in b['attempts']
        b['attempts'][name]=dict(at=now(),key=k,state='running')
        put(BOOK,b)
        return True
def run(name):
    dest=HOME/(name+'.json')
    if dest.exists():return read(dest)
    m=preflight(name)
    k=read(OUT/'design'/(name+'.json'))['key']
    t=time.time()
    if not reserve(name,k):return dict(id=name,ok=False,reason='time_or_cost')
    row=dict(id=name,key=k,source='self_screen',model=S['model'],ok=False,readable=False)
    def tick(j,*a):
        if time.time()-epoch>875:raise TimeoutError('screen elapsed')
        if j%80==0:log(name,j//40,'T')
    try:
        y=run_forward(m,pulse=tick)
        if 'failure' in y:row.update(reason='det',step=y['failure'].item() if hasattr(y['failure'],'item') else y['failure'])
        else:
            c=y['cm'];q=y['R'][:,1,3:]
            roll=np.rad2deg(np.arctan2(q[:,2,1],q[:,1,1]))
            cycle=np.diff(c[160::40],axis=0);z=cycle[:,2]
            drag=np.zeros(4);persistent=False
            if (abs(z)>.35).sum()>=2:
                zeros=np.zeros(len(m.P),dtype=int)
                for i in range(160,320):
                    _,p,_,slip=reactions(y['x'][i],y['v'][i],y['R'][i],arrays(m),i*STRIDE,zeros,zeros,zeros)
                    if p.sum()>.01*m.total*.00981:drag[(i-160)//40]+=3*slip[:,:,3].sum()/p.sum()
                fast=(abs(z)>.35)&(drag>.50)
                persistent=bool((fast[1:]&fast[:-1]&(z[1:]*z[:-1]>0)).any())
            D=cycle[:,0].mean();peak=abs(roll).max();side=abs(c[160:,2]-c[160,2]).max()
            issues=[k for k,v in dict(no_start=D<=0,turn=peak>12,side=side>2,slip=persistent).items() if v]
            row.update(ok=not issues,readable=True,reason=','.join(issues) or 'ok',D=D,peak_roll=peak,side=side,
                drift=z,cycles=cycle[:,0],sustained=persistent,drag_if_needed=drag)
            pack(HOME/(name+'.npz'),cm=c,roll=roll)
    except Exception as ex:row.update(reason=repr(ex));traceback.print_exc()
    row.update(seconds=time.time()-t)
    put(dest,row)
    with LOCK:
        b=read(BOOK);b['attempts'][name].update(state='finished',seconds=row['seconds'],reason=row['reason']);put(BOOK,b)
    log('screen',name,row['reason'],row.get('D'),row.get('side'))
    return read(dest)
def main():
    global epoch
    requested=['S00','S01','S02','S03','S05']
    if not BOOK.exists():
        put(BOOK,dict(start=now(),epoch=time.time(),attempts={},order=requested,rule='Exclude sustained slide, no start, turnover and scored side >2. Prefer low side (<1), then forward distance. No screening gradient.'))
    epoch=read(BOOK)['epoch']
    with ThreadPoolExecutor(2) as pool:
        rows=list(pool.map(run,requested));valid=[r for r in rows if r.get('readable')]
        if valid and sum(r['sustained'] for r in valid)>len(valid)/2:
            for r in [u for u in valid if u['sustained']][:2]:
                if time.time()-epoch>690:break
                b=birth(int(r['id'][1:]),True)
                if b['ok']:rows.append(run(b['id']))
    table('screening',rows)
    ok=[r for r in rows if r['ok'] and (not r['id'].endswith('s') or r['side']<.7*read(HOME/(r['id'][:-1]+'.json'))['side'])]
    selected=max(ok,key=lambda r:(r['side']<1.,r['D']))['id'] if ok else None
    put(OUT/'selection.json',dict(at=now(),source='self_screen',selected=selected,rule=read(BOOK)['rule'],count=len(read(BOOK)['attempts']),
            readable=len(valid),persistent=sum(r['sustained'] for r in valid),elapsed=time.time()-epoch))
    log('selected',selected)
if __name__=='__main__':main()
