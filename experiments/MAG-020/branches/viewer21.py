"""Build a local, dependency-free motion viewer. Source movies are kept once in Git."""
import base64
import sys
import json
from com21 import HERE,A,read,series,digest
def panel(high,portable):
    v,ids,hashes=series(high)
    key='validated' if high else 'round3'
    record=read(A/(key+'.json'))
    mp4=A/(key+'.mp4')
    assert record['mp4']['sha']==digest(mp4) and record['mp4']['dt_ms']==5
    assert record['mp4']['fps']==20 and record['mp4']['frames']==(v.shape[1]-1)//5+1
    assert ids==[u['id'] for u in record['runs']]
    assert hashes==[u['source']['trace_sha'] for u in record['runs']]
    rel=mp4.relative_to(HERE).as_posix()
    src=('data:video/mp4;base64,'+base64.b64encode(mp4.read_bytes()).decode('ascii')) if portable else rel
    return dict(id=key,src=src,motion=v.round(7).tolist(),ids=ids,duration=v.shape[1]-1,
                level='原网格  ·  六圈' if high else '粗网格  ·  四圈',
                mesh='32 × 6 × 8' if high else '16 × 6 × 5')
def build(high,portable):
    panels=[panel(h,portable) for h in ([True,False] if high else [False])]
    raw=(HERE/'viewer21.template.html').read_text(encoding='utf-8')
    output=HERE/'K1.html'
    if not high and (A/'validated.json').is_file():
        output=HERE/'K1-preview.html'
    if portable:output=HERE.parent/'local'/'K1-offline.html'
    output.write_text(raw.replace('__SIMULATIONS__',json.dumps(panels,ensure_ascii=False,separators=(',',':'))),encoding='utf-8',newline='\n')
    print(output.name,len(panels),output.stat().st_size)
if __name__=='__main__':
    build('--low' not in sys.argv[1:],'--portable' in sys.argv[1:])
