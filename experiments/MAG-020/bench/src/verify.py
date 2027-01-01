"""Audit the packaged K1 files, independently reading binary STL and the record tables."""
import csv, hashlib, json, math
from pathlib import Path
from collections import Counter
import numpy as np
from PIL import Image
from pypdf import PdfReader

root=Path(__file__).resolve().parents[1]
def read(p): return json.loads((root/p).read_text(encoding='utf8'))
def table(p): return list(csv.reader((root/p).read_text(encoding='utf-8-sig').splitlines()))
def verify():
    g=read('geometry-check.json')
    for group,n in [('STL',7),('reference',5)]:
        assert len(g[group])==n==len(list((root/group).glob('*.stl')))
        for name,rec in g[group].items():
            raw=(root/group/(name+'.stl')).read_bytes()
            assert hashlib.sha256(raw).hexdigest()==rec['sha256']
            num=int.from_bytes(raw[80:84],'little')
            assert num==rec['faces'] and len(raw)==84+50*num
            t=np.ndarray((num,3,3),'<f4',buffer=raw,offset=96,strides=(50,12,4)).astype(float)
            v=np.einsum('ij,ij->',t[:,0],np.cross(t[:,1],t[:,2]))/6
            assert abs(v-rec['volume_mm3'])<.001 and v>0
            vs,ix=np.unique(t.reshape(-1,3),axis=0,return_inverse=True)
            np.testing.assert_allclose(np.ptp(vs,axis=0),rec['size_mm'],atol=1e-5,rtol=0)
            ix=ix.reshape(-1,3)
            edges=Counter(zip(ix.ravel(),np.roll(ix,-1,axis=1).ravel()))
            assert all(a!=b and c==edges[b,a]==1 for (a,b),c in edges.items())
            assert rec['one_connected_closed_mesh'] and rec['min_slice_area_mm2']>0
    assert math.isclose(g['insert_gaps_mm_capped_at_10']['outside_board'],1.54,abs_tol=1e-5)
    assert abs(g['net_body_silicone_mm3']-10400)<52
    print('12 STL: file identity, directed edge pairs, bounds and positive volumes verified.')
    m=read('section-source.json')
    assert hashlib.sha256((root/'section.npz').read_bytes()).hexdigest()==m['section_snapshot']
    with np.load(root/'section.npz',allow_pickle=False) as f:
        np.testing.assert_array_equal(f['time_ms'],np.arange(0,961,10))
        assert all(len(f[k])==97 and np.all(np.isfinite(f[k])) for k in ['body','rear','front','pcb','battery'])
        x=f['cm_XZ_mm'][:,0]
        assert len(x)==961
        np.testing.assert_allclose([x[240]-x[0],x[-1]-x[240]],[m['cm_gain_pre_mm'],m['cm_gain_run_mm']],atol=1.e-7)
        assert np.allclose([x[240]-x[0],x[-1]-x[240]],[12.67123438,19.08915738],atol=1e-7)
    with Image.open(root/'K1-start.gif') as im:
        assert im.n_frames==m['frames']==97
        for i in range(im.n_frames):
            im.seek(i); im.load()
            assert im.info['duration']==(100 if i<96 else 1600)
    print('97 sampled sections and GIF frames, 961 CM samples, position differences and playback timings verified.')
    r=table('field-5mm.csv')
    assert len(r)==21 and {len(row) for row in r}=={14}
    for i in range(1,21,4):
        b=np.array([row[6:9] for row in r[i:i+4]],float)
        np.testing.assert_allclose(b[:2],-b[2:],atol=.001)
    assert abs(float(r[1][8])-1220*2/3*(25/84)**3)<.00051
    assert abs(float(r[2][6])-1220/3*(25/84)**3)<.00051
    rows=table('采购清单.csv')
    assert len(rows)==25 and {len(row) for row in rows}=={9}
    pdf=PdfReader(root/'output/pdf/K1-bench.pdf')
    assert len(pdf.pages)==4
    for page,phrase in zip(pdf.pages,['足底下模','定向充磁','相机畸变','力电 LIR1025']):
        assert phrase in page.extract_text()
    print('4 PDF pages, 24 procurement entries and 20 field references verified.')
if __name__=='__main__': verify()
