"""End-of-round and final animations from verified COMSOL node samples."""
from read21 import *
import movies20 as mov
from movies20 import rep,ren,film,basic
import shutil
A=HERE/'animation';S=A/'samples'
S.mkdir(parents=True,exist_ok=True)
for module in [mov,rep,ren,film]:
    module.A=A;module.S=S;module.TMP=TMP;module.INDEX=TMP/'native'
rep.INDEX.mkdir(parents=True,exist_ok=True)
rep.PLAN=TMP/'plans';rep.PLAN.mkdir(parents=True,exist_ok=True)
rep.JOB=JOB
rep.trajectory=lambda n:record(n)[:3]
rep.design=lambda q:(POSE,shape(q.get('shape',ZERO))[0])
def samples(names):
    p=A/'samples.json'
    d=read(p) if p.exists() else dict(step_ms=5,unit_mm=1.e-6,source_axes='X,Z,-Y',cases={})
    for name in dict.fromkeys(names):
        put(rep.INDEX/f'{name}.json',spec(name))
        put(rep.PLAN/f'{name}.json',read(artifact(name)/'plans'/f'{name}.json'))
        if name not in d['cases']:
            if name in REF:
                base=HERE.parent/'animation'
                src=base/'samples'/f'{name}.npz'
                if src.exists():
                    shutil.copyfile(src,S/src.name)
                    d['cases'][name]=read(base/'samples.json')['cases'][name]
                else:
                    rep.JOB=CACHE
                    try:d['cases'][name]=rep.extract(name)
                    finally:rep.JOB=JOB
            else:d['cases'][name]=rep.extract(name)
            put(p,d)
        rep.data(name)
def draw(key,chosen):
    high=key=='validated'
    parent='HC' if high else 'LC'
    rows=[(parent,'初形','K1',film.NOTE)]
    for b,title,c in [('A','A  前进',film.BLUE),('B','B  左移',film.RED),('C','C  稳板','#8050a2')]:
        n=chosen.get(b)
        if not n or not solved(n):continue
        label='保留初形' if n==parent else ('送检结果' if high else '本轮保留')
        assert spec(n)['spec']['level']==('H' if high else 'L')
        rows.append((n,title,label,c))
    if key=='firstpair':
        rows=[('LC','初形','K1',film.NOTE),('G0p','正扰动','RMS 35.9 μm',film.TEAL),('G0m','负扰动','RMS 35.8 μm',film.RED)]
    ids=[r[0] for r in rows]
    if len(rows)<2 or len(set(ids))==1:return
    old=A/(key+'.json')
    if old.exists():
        r=read(old)
        if [v['id'] for v in r['runs']]==ids and all((A/(key+'.'+suffix)).is_file() and
               sha(A/(key+'.'+suffix))==r[suffix]['sha'] for suffix in ('gif','mp4')):return
    samples(ids)
    lim=mov.limits(list(dict.fromkeys(ids)))
    title='K1    三分支六圈复核' if high else f'K1    第 {key[-1]} 轮保留构型'
    sub='COMSOL 6.1    /    同一磁源与充磁    /    '+('原网格 32 × 6 × 8' if high else '粗网格 16 × 6 × 5')+'    /    名称代表目标'
    if key=='firstpair':
        title='K1    首对联合形态扰动'
        sub='COMSOL 6.1    /    粗网格四圈    /    转向、磁源与充磁相同    /    尚未选为分支'
    film.SCENES[key]=(title,sub,lim,rows)
    film.Plate=basic;film.encode(key)
if __name__=='__main__':
    if all(solved(n) for n in ['G0p','G0m']):draw('firstpair',{})
    for k in (1,2,3):
        f=DATA/f'round{k}.json'
        if f.exists():draw('round'+str(k),read(f)['parents'])
    if (DATA/'endpoints.json').exists():draw('validated',read(DATA/'endpoints.json')['high'])
