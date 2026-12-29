"""Use pinned MAG-017B archives. Usage: python old_updates.py path/to/experiments/MAG-017B/study/evidence"""
import numpy as np,csv,sys,hashlib,io
from pathlib import Path
pins={'B0a8':'acf5bfcf37e46c42e1d684c3a0a801e538477d70','B1v':'3858df6794c6afbd1044db79c8109f6432990776','R0a8':'9d03f7d6ffb4d9e17ca61a4ad5cab36ccf8a08f5','R1v':'611dc543de6f82cddd86cdbb32ff48e2b9b2448e'}
def compute(base):
    rows=[]
    for label,digest in pins.items():
        raw=(base/(label+'.npz')).read_bytes()
        assert hashlib.sha1(b'blob '+str(len(raw)).encode()+b'\0'+raw).hexdigest()==digest
        with np.load(io.BytesIO(raw)) as z:
            a=z['data'];x=z['cm'][:,0]
        np.testing.assert_allclose(a[:,0]*1e3,np.arange(321)*3,atol=1e-6)
        np.testing.assert_allclose(a[:,2]/a[:,1]*1e3,x,atol=1e-6)
        r=a[80:,7]/(9.81*a[80:,1])
        v=max((r[k:]-r[:-k]).max() for k in [1,2])
        rows.append(dict(run=label,S6_recomputed_mm=x[-1]-x[80],original_last4_mm_per_turn=(x[-1]-x[160])/4,
                    drive_peak_bw=r.max(),drive_peak_ms=240+3*r.argmax(),rise_within6ms_bw=v,
                    drive_mean_bw=((r[1:]+r[:-1])*.5).mean(),sha=digest))
    return rows
if __name__=='__main__':
    rows=compute(Path(sys.argv[1]))
    with Path(__file__).with_name('old_updates.csv').open('w',encoding='utf-8-sig',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
    for r in rows:print(r['run'],r['S6_recomputed_mm'],r['drive_peak_bw'],r['drive_peak_ms'])
    for i in (0,2):
        print('changes %',[round(100*(rows[i+1][k]/rows[i][k]-1),3) for k in ('S6_recomputed_mm','drive_peak_bw')])
