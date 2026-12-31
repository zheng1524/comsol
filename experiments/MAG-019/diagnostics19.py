"""Replay fixed traces at sparse sampling and with a virtual, level sight line."""
from motion19 import (np,OLD,OUT,MET,PRIOR,trajectory,read,board,readout,PROBE,savecsv)
def sampling(t,T):
    pts=np.c_[t['X']-t['X'][0],t['Z'][0]-t['Z']]
    p=pts[-1]
    base=np.linalg.norm(np.diff(pts,axis=0),axis=1).sum()
    for stride in (1,2,3,4,6,T):
        ids=np.r_[np.arange(0,len(pts)-1,stride),len(pts)-1]
        path=np.linalg.norm(np.diff(pts[ids],axis=0),axis=1).sum()
        assert path<=base+1.e-8
        yield dict(period_ms=T,stride_ms=stride,mode='ends' if stride==T else 'sample',
                   X=p[0],Y=p[1],path=path,forward_ratio=p[0]/max(path,1.e-12),
                   straight=np.linalg.norm(p)/max(path,1.e-12))
def mounting(t,b):
    pitch,yaw=np.deg2rad(t['pitch']),np.deg2rad(t['yaw'])
    axis=np.c_[np.cos(pitch)*np.cos(yaw),-np.cos(pitch)*np.sin(yaw),np.sin(pitch)]
    normal=np.c_[b['nx'],b['ny'],b['nz']]
    np.testing.assert_allclose((axis*normal).sum(1),0.,atol=1.e-8)
    for angle in range(-20,21):
        new=b.copy();a=np.deg2rad(angle)
        new['nx'],new['ny'],new['nz']=(normal*np.cos(a)+axis*np.sin(a)).T
        yield dict(degrees=angle,**readout(new,30.))
def sensitivity():
    ratios=[];lines=[];mounts=[]
    for src,source,prior in ((OLD/'results'/'metrics','MAG018',True),(MET,'MAG019',False)):
        for f in sorted(src.glob('*.json')):
            if not read(f)['solved']:continue
            n=f.stem;t,T,m=trajectory(n,prior)
            tag=dict(batch=source,name=n,root=m['root'],grid=m['level'],cycles=(len(t)-1)//T)
            ratios.extend(dict(**tag,**r) for r in sampling(t,T))
            if prior and n not in PRIOR:continue
            if not prior and not (PROBE/(n+'.csv')).exists():continue
            b=board(n,prior)
            mounts.extend(dict(**tag,**r) for r in mounting(t,b))
            flat=b.copy();flat['nx']=0.;flat['ny']=0.;flat['nz']=1.
            # A kinematic sensitivity test. No physical trajectory is changed.
            for mode,c in [('pcb',b),('ideal_vertical',flat)]:
                for span,x in [('net',t['X'][-1]-t['X'][0]),('strip_30mm',30.)]:
                    data=readout(c,x)
                    lines.append(dict(**tag,ray=mode,span=span,limit=x,**data))
    savecsv(OUT/'temporal_sampling.csv',ratios)
    savecsv(OUT/'sightline.csv',lines)
    savecsv(OUT/'mounting.csv',mounts)
    for item in lines:
        if item['ray']=='pcb' and item['span']=='strip_30mm':
            m=next(q for q in mounts if q['batch']==item['batch'] and q['name']==item['name'] and q['degrees']==0)
            assert abs(m['coverage']-item['coverage'])<1.e-8
    archived=[r for r in ratios if r['batch']=='MAG018']
    def a(stride):
        return np.array([r['forward_ratio'] for r in archived if (r['mode']=='ends' if stride==0 else r['stride_ms']==stride)])
    assert len(a(1))==73
    for s in (1,2,4,0):
        d=abs(a(s)-a(1))
        print(s,'median and max absolute difference',round(float(np.median(d)),5),round(float(d.max()),5),
              'at or above .25',int(sum(a(s)>=.25)))
    return lines
if __name__=='__main__':sensitivity()
