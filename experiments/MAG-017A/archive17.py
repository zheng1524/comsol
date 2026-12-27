"""Recover all readable 8T records under the compatible assembly before cleanup."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent/'preserved'))
from bind17 import *
P15=ROOT.parent.parent/'MAG-015'/'study';P16=P15.parent.parent/'MAG-016'/'study'
def audit():
    out=[]
    assert read(P15.parent/'config.json')==CFG==read(P16.parent/'config.json')
    for p,source,method in [(P15,'outcomes','generalized-alpha'),(P15,'screening','Q1-original'),(P16,'motion','BDF')]:
        with (p/(source+'.csv')).open(encoding='utf-8-sig',newline='') as f:old=list(csv.DictReader(f))
        for r in old:
            case=r.get('case',r.get('id',r.get('run')))
            name='S00' if case=='T8' else case
            trace=r.get('label',case)
            screen=source=='screening'
            folder=(P15 if name=='S00' else p)/'design'
            rec=read(folder/(name+'.json'));d=rec['pose'];g=rec['geometry']
            a=load(folder/(name+'.npz'))['a']
            assert rec['hashes']==[sha(x) for x in a] and rec['key']==digest([CFG,rec['hashes'],d])
            assert g['ok'] and g['lead'] and g['cover_min_field']>=-1e-6
            t=p/('screen' if screen else 'tracks')/(trace+'.npz')
            raw=load(t);c=raw['cm']
            assert c.shape==(321,3) and len(raw['roll'])==321
            dx=np.diff(c[160::40,0])
            assert abs(dx.mean()-float(r['D']))<1.e-7
            if not screen:
                assert len(raw['ratio'])==len(raw['nm'])==321
                assert abs(raw['data'][-1,0]-.96)<1.e-8
            if method=='generalized-alpha':
                u=read(p/'runs'/(trace+'.json'))
                assert u['state']=='solved' and u['key']==rec['key'] and u['trace']['consecutive']
            anchor={'R2_cores':'R2_corrected','R1_cores':'R1_free','S05':'S03','S01':'S03'}.get(name,'S00')
            b=load(P15/'design'/(anchor+'.npz'))['a']
            xor=np.logical_xor(a>0,b>0).sum((1,2,3))*H**3
            status={'S00':'指定原版','R2_corrected':'指定末版','R1_free':'联合更新中间件','S02':'同源异位姿','S03':'037 最优'}.get(name)
            if not status:
                if name in ['S01','S05']:status='同族低于 S03'
                elif name in ['R2_cores','R1_cores']:status='与同轮联合件接近'
                elif p==P16:status='S00 单块微扰验向'
                else:status='019 同轮微扰或单块试探'
            out.append(dict(round=p.parent.name,table=source,method=method,case=case,id=name,
                family=d['parent'],decision=status,D_old=dx.mean(),dx=dx,
                peakZ=r.get('peak_side',r.get('peak_side_mm',r.get('side'))),
                roll_deg=r.get('peak_roll_deg',r.get('roll_deg',r.get('peak_roll'))),
                sustained=r.get('sustained','see original checks'),support=r.get('support',r.get('mean_support','not recorded')),
                angles=d['angles'],Q=d['Q'],tilt=d['tilt_deg'],gap=g['min_gap'],goal=g['cores'],
                compare=anchor,xor_grid_mm3=xor,geometry_key=rec['key'],trace=t.relative_to(P15.parent.parent).as_posix(),frames=len(c),sha256=filehash(t)))
    assert len(out)==22
    table('../../study/history',out)
    print('Historical traces and hashes verified',len(out))
if __name__=='__main__':audit()
