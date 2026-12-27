"""Offline consistency checks on the submitted tables, playback streams and historical cleanup receipts."""
from pathlib import Path
import csv,hashlib,json,subprocess,sys
from PIL import Image
import numpy as np
import imageio_ffmpeg
here=Path(__file__).resolve().parent
def read(f):return json.loads((here/f).read_text(encoding='utf-8-sig'))
def sha(p):
    with p.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def rows(f):
    with (here/f).open(encoding='utf-8-sig',newline='') as h:return list(csv.DictReader(h))
def verify():
    files=[]
    for line in (here/'SHA256.txt').read_text().splitlines():
        expected,p=line.split('  ',1)
        if p=='README.md':p='HANDOFF.md'
        assert sha(here/p)==expected,p
    plan=rows('plan_all.csv');assert len(plan)==29 and plan==rows('preserved/plan_all.csv')
    assert rows('plan_checked.csv')==rows('plan.csv')
    for r in plan:
        name=r['id']
        src=(here.parent/'MAG-015'/'study'/'design' if r['group']=='history' else here/'design')
        for ext in ('.npz','.json'):
            assert sha(src/(name+ext))==sha(here/'preserved'/'inputs'/(name+ext))
    before=read('study/readback_before.json');after=read('study/readback_after.json')
    assert before['fingerprint']==after['fingerprint']
    assert before['manifest_sha256']==after['manifest_sha256']==sha(here/'preserved/manifest.sha256')
    for line in (here/'preserved/manifest.sha256').read_text().splitlines():
        h,f=line.split('  ',1);assert sha(here/'preserved'/f)==h
    data=rows('study/results.csv');checks=rows('study/rebuilt.csv')
    assert len(data)==len(checks)==32 and not any(bool(r['D']) for r in data if r['status']=='numerical')
    assert len({r['cache_key'] for r in data})==32
    assert len(rows('study/cycles.csv'))==len(rows('study/phases.csv'))==4*sum(bool(r['D']) for r in data)
    for r in data:
        if r['D']:assert abs(sum(json.loads(r['cycles']))/4-float(r['D']))<1.e-10
    picked=rows('study/shortlist.csv')
    assert len({r['id'] for r in picked})==6
    assert [r['run_id'] for r in picked]==before['selected']
    for r in picked:
        assert float(r['D'])==max(float(q['D']) for q in data if q['id']==r['id'] and q['status']=='pass')
    b=read('study/storage_before.json');a=read('study/storage_after.json')
    assert b['plan_sha256']==sha(here/'study/cleanup_plan.csv')
    proposed=rows('study/cleanup_plan.csv');done=rows('study/cleanup_done.csv')
    assert len(proposed)==len(done)==368
    for u,v in zip(proposed,done):
        assert all(u[k]==v[k] for k in ('root','path','group','bytes','allocated')) and v['action']=='deleted'
    for k,d in b['scope'].items():
        last=a['scope'][k]
        assert d.get('head')==last.get('head') and not d.get('status') and not last.get('status')
        assert sum(int(u['allocated']) for u in done if u['root']==k)==d['allocated']-last['allocated']
    for p in sorted((here/'figures').iterdir()):
        info={'file':p.name,'sha256':sha(p)}
        if p.suffix=='.mp4':
            frames=imageio_ffmpeg.read_frames(str(p),input_params=['-threads','1'])
            head=next(frames);count=0
            for frame in frames:
                assert len(frame)==np.prod(head['size'])*3
                count+=1
            assert count==161 and head['fps']==15
            info.update(frames=count,size=head['size'])
        else:
            with Image.open(p) as img:
                for i in range(img.n_frames):img.seek(i);img.load()
                if p.suffix=='.gif':assert img.n_frames==81
                info.update(size=img.size,frames=img.n_frames)
        files.append(info)
        print(p.name,info['frames'],flush=True)
    assert len([r for r in files if r['file'].endswith('.mp4')])==7
    if '--write' in sys.argv:
        (here/'study/media.json').write_text(json.dumps(files,indent=1)+'\n',encoding='utf8',newline='\n')
    else:assert json.loads(json.dumps(files))==read('study/media.json')
    print('PASS')
if __name__=='__main__':verify()
