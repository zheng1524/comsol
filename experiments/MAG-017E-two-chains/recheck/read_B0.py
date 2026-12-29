"""Quick, read-only B0 measurements from the exact original batch.log. No solver, status or ranking."""
import argparse, hashlib, math, json
from pathlib import Path
from recover_b0 import LOG, need

def measure(path):
    h=hashlib.sha256();data=[];mag=[];nodes=[]
    with path.open('rb') as f:
        for row in f:
            h.update(row)
            if row.startswith(b'M17 DATA '):data.append([float(s) for s in row[9:].split()])
            elif row.startswith(b'M17 MAG '):mag.append([float(s) for s in row[8:].split()])
            elif row.startswith(b'M17 NODE '):nodes.append(int(row.split(None,3)[2]))
    need(h.hexdigest()==LOG,'Not the original B0 batch.log. Check that the file is complete, unedited and not transcoded.')
    need(len(data)==len(mag)==1201 and nodes==list(range(1201)),'export count or index')
    for i,(u,v) in enumerate(zip(data,mag)):
        need(len(u)==22 and len(v)==14 and all(map(math.isfinite,u+v)),'bad record')
        need(u[1]>0 and abs(u[0]-i*.001)<1.e-8 and abs(u[0]-v[0])<1.e-8,'mass or time')
    x=[a[2]/a[1]*1000 for a in data];z=[a[4]/a[1]*1000 for a in data]
    r=[a[7]/(a[1]*9.81) for a in data];win=range(300,1201)
    circles=[x[j+150]-x[j] for j in range(300,1200,150)]
    peak=max(win,key=r.__getitem__)
    # Use the earliest end and shortest matching window, as in stability.contact.
    rise,i,j=max(((r[j]-r[j-h],j-h,j) for j in win for h in range(7)),key=lambda item:item[0])
    need(abs(sum(circles)-(x[1200]-x[300]))<1.e-8,'cycle accounting')
    return dict(case='B0',source_sha256=LOG,grade='direct_observations_only_no_eligibility',
       X300_mm=x[300],X1200_mm=x[1200],S6_mm=x[1200]-x[300],preload_dx_mm=x[300]-x[0],
       cycles_mm=circles,peak_bw=r[peak],peak_ms=peak,max_rise_bw=rise,rise_window_ms=[i,j],
       peak_side_from_drive_start_mm=max(abs(z[k]-z[300]) for k in win),
       sampled_zero_load_frames=sum(r[k]<=1.e-8 for k in win))
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('log',type=Path)
    print(json.dumps(measure(p.parse_args().log),allow_nan=False,indent=2))
