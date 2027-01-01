"""Independent re-read of committed artifacts. No solver, no optimization."""
import csv,sys
from pathlib import Path
from PIL import Image
import imageio_ffmpeg as ff
from measure20 import HERE, PREV, INPUT, OUT, MET, INDEX, PLAN, TRACE, REF, record, support, metrics, e, seed, read, put, sha, np
from movies20 import A, rep
from gait20 import kinematics,events
from paired20 import test
from screen20 import rig_for
from board20 import source, inspection
from phase20 import binned
def table(path):
    with path.open(encoding='utf8') as f:return list(csv.DictReader(f))
def eq(row,saved):
    assert set(row)==set(saved)
    for key,v in row.items():
        if isinstance(v,str):assert saved[key]==v,(key,v,saved[key])
        else:assert np.isclose(v,float(saved[key]),atol=1e-8,rtol=1e-8),(key,v,saved[key])
def run():
    test()
    source()
    board=table(OUT/'board_windows.csv')
    phase=table(OUT/'phase.csv')
    plan={p.stem for p in PLAN.glob('*.json')}
    assert set(read(A/'samples.json')['cases'])==plan
    for folder,suffix in [(MET,'.json'),(INDEX,'.json'),(TRACE,'.csv'),(A/'samples','.npz')]:
        assert {p.stem for p in folder.glob('*'+suffix)}==plan
    gaits=table(OUT/'gait.csv');marks=table(OUT/'markers.csv');report=table(OUT/'measures.csv')
    cases={}
    for n in list(REF)+sorted(plan):
        t,T,m,v=record(n);spec=v['spec']
        r=metrics(n);p=r[0]
        assert p['steps']==spec['driven'] and len(t)-1==p['steps']*T
        assert e.obs.flags(None,m)[0]==m['fail']
        assert p['max_zero_ms']==m['flight_ms'] and np.isclose(m['peak'],p['peak'])
        rows=[a for a in report if a['case']==n]
        assert len(rows)==len(r)
        for rec,s in zip(r,rows):eq(rec,s)
        samples=None
        if n in plan:
            a=read(PLAN/f'{n}.json')
            assert set(a)-{'turn'}=={'name','root','h','T','x','level','cycles'}
            assert a['name']==n and a['T']==T and a['cycles']==p['steps'] and a['level']==m['level']
            geo,fields=seed(m['root'])
            assert spec['pose']==geo
            assert spec['rig']==rig_for(a)
            if m['root'] in ('K1','K1R'):
                grid=read(OUT/f"grid_{m['root']}_{a['level']}.json")
                assert grid['tb']==v['meta']['tb']
                samples=kinematics(n)
                saved=[a for a in marks if a['case']==n]
                assert len(saved)==len(samples)
                for rec,s in zip(samples,saved):eq(rec,s)
            else:rep.data(n)
        history=events(n,samples)
        windows=inspection(n)
        other=[a for a in board if a['case']==n]
        assert len(other)==len(windows)
        for rec,s in zip(windows,other):eq(rec,s)
        if n in ('L79','LC','HC'):
            phase_records=binned(n)
            matching=[a for a in phase if a['case']==n]
            assert len(matching)==len(phase_records)
            for rec,s in zip(phase_records,matching):eq(rec,s)
        prev=[a for a in gaits if a['case']==n]
        assert len(prev)==len(history)
        for rec,s in zip(history,prev):eq(rec,s)
        checks=dict(physical=not m['fail'],all_steps_1mm=p['passed_mm']==p['steps'],direction=p['min_signed']>0,
              support=p['on05_pct']>=95,moderate_mean=1<=p['world_x']<=3)
        cases[n]=dict(source='MAG-020' if n in plan else 'MAG-019',windows=len(r),
                      cycles=p['steps'],trace=m['trace_sha'],log=m['timing']['log_sha'],
                      checks=checks,all_preferred=all(checks.values()))
        print(n,'preferred',cases[n]['all_preferred'],[k for k,v in checks.items() if not v])
    media={}
    for gf in sorted(A.glob('*.gif')):
        doc=read(gf.with_suffix('.json'));vid=gf.with_suffix('.mp4')
        assert sha(gf)==doc['gif']['sha'] and sha(vid)==doc['mp4']['sha']
        assert ff.count_frames_and_secs(str(vid))[0]==doc['mp4']['frames']
        with Image.open(gf) as im:
            assert im.n_frames==doc['gif']['frames'] and list(im.size)==doc['gif']['size']
            for i in range(im.n_frames):
                im.seek(i);im.load()
                assert im.info['duration']==(1600 if i==im.n_frames-1 else 100)
        for r in doc['runs']:
            assert read(A/'samples.json')['cases'][r['id']]==r['source']
        media[gf.stem]=dict(gif=sha(gf),mp4=sha(vid),frames=doc['gif']['frames'])
    assert {p.stem for p in A.glob('*.mp4')}==set(media)
    figs={p.name:sha(p) for p in sorted((HERE/'figures').glob('*')) if p.is_file()}
    put(OUT/'verified.json',dict(cases=cases,media=media,figures=figs))
    print('verified',len(plan),'fresh,',len(REF),'references,',len(media),'animation sets,',len(figs),'figure files')
if __name__=='__main__':run()
