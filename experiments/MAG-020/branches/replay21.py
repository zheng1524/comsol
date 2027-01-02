"""End-of-round and final animations from verified COMSOL node samples."""
from read21 import *
from search21 import choose, BR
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
BOARD_READOUT='PCB normal, maximum pairwise angle in the trailing 6 ms, 1 ms samples, degrees'
def window_angles(name):
    # The display samples the full 1 ms history. The first complete window
    # ends at 6 ms. Do not treat missing early windows as zero movement.
    _,period,_,u=raw(name)
    z=np.c_[u['nx'],u['ny'],u['nz']]
    z/=np.linalg.norm(z,axis=1)[:,None]
    windows=np.stack([z[t:t+len(z)-6] for t in range(7)],axis=1)
    out=np.full(len(u),np.nan)
    out[6:]=np.degrees(np.arccos((windows@windows.transpose(0,2,1)).min((1,2)).clip(-1,1)))
    np.testing.assert_allclose(np.percentile(out[2*period+6:],90),summary(name)['late']['jitter'],atol=1.e-8)
    return out
class BoardPlate(basic):
    def __init__(self,key):
        super().__init__(key)
        self.angles={n:window_angles(n) for n,*_ in self.rows}
    def draw(self,i):
        image=super().draw(i)
        d=film.ImageDraw.Draw(image)
        for j,(n,*_) in enumerate(self.rows):
            a=self.angles[n][i*film.STEP]
            value=f'{a:.2f}°' if np.isfinite(a) else '—'
            film.tx(d,film.LEFT[1]+film.PW-14,film.TOP+j*self.rh+22,
                    f'PCB 近 6 ms 摆角  {value}',19,film.INK,True,'rm')
        return image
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
    if key=='shared':
        # Use the original feasibility checks and objectives on the same 10
        # probes, without writing any search decision or changing any parent.
        g=read(DATA/'00_probes.json')
        assert all(physical(r[k]['input']['name']) for r in g['pairs'] for k in ('plus','minus'))
        f,l,c=[choose('LC',b,g,[])['selected'] for b in BR]
        rows=[('LC','初形','K1',film.NOTE),(f,'A  推进','共用试件预选',film.BLUE),
              (l,'B  左移','共用试件预选',film.RED),
              (c,'C  稳板','共用试件预选','#8050a2')]
    ids=[r[0] for r in rows]
    if len(rows)<2 or len(set(ids))==1:return
    show_board=high or key=='round3'
    old=A/(key+'.json')
    if old.exists():
        r=read(old)
        if (not show_board or r.get('board_readout')==BOARD_READOUT) and [v['id'] for v in r['runs']]==ids and all((A/(key+'.'+suffix)).is_file() and
               sha(A/(key+'.'+suffix))==r[suffix]['sha'] for suffix in ('gif','mp4')):return
    samples(ids)
    lim=mov.limits(list(dict.fromkeys(ids)))
    title='K1    三分支六圈复核' if high else f'K1    第 {key[-1]} 轮保留构型'
    sub='COMSOL 6.1    /    同一磁源与充磁    /    '+('原网格 32 × 6 × 8' if high else '粗网格 16 × 6 × 5')+'    /    名称代表目标'
    if show_board:
        sub='COMSOL 6.1    /    '+('原网格 32 × 6 × 8' if high else '粗网格 16 × 6 × 5')+'    /    球心 (50, 0, −79) mm，反转    /    充磁固定'
    if key=='firstpair':
        title='K1    首对联合形态扰动'
        sub='COMSOL 6.1    /    粗网格四圈    /    转向、磁源与充磁相同    /    尚未选为分支'
    if key=='shared':
        title='K1    三分支预选对照，正式更新前'
        sub='COMSOL 粗网格    /    球心 (50, 0, −79) mm，反转    /    按各分支约束与得分筛选'
    film.SCENES[key]=(title,sub,lim,rows)
    film.Plate=BoardPlate if show_board else basic
    film.encode(key)
    if show_board:
        put(old,dict(read(old),board_readout=BOARD_READOUT))
if __name__=='__main__':
    if sys.argv[1:]==['--shared']:
        draw('shared',{})
        sys.exit(0)
    if all(solved(n) for n in ['G0p','G0m']):draw('firstpair',{})
    for k in (1,2,3):
        f=DATA/f'round{k}.json'
        if f.exists():draw('round'+str(k),read(f)['parents'])
    if (DATA/'endpoints.json').exists():draw('validated',read(DATA/'endpoints.json')['high'])
