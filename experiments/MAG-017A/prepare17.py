"""Resolve 12 candidates and 2 exact historical versions. No solver is started."""
from pathlib import Path
from copy import deepcopy
import json,hashlib,csv,argparse
import numpy as np
BASE=Path(__file__).resolve().parent
HISTORY={
    'S00':'5a8ae0dec875acdc58e0a2787d9a760fcf27546721df2789cf5140be76a1c4a7',
    'R2_corrected':'e748af30cb4c240937ae74d865d63a2b505c16fb4226e49decd26737e7dc9508'}
N=['N17001','N17002','N17004','N17005','N17007','N17009']
B=[f'B{i:02d}' for i in range(1,7)]
def sha(b):return hashlib.sha256(b).hexdigest()
def read(p):return json.loads(p.read_text(encoding='utf-8-sig'))
def original_paths(root,k):
    folder=(Path(root)/'MAG-015'/'study'/'design' if k in HISTORY else BASE/'design')
    return folder/(k+'.json'),folder/(k+'.npz')
def source(root,k):
    meta,path=original_paths(root,k)
    if k in HISTORY and sha(path.read_bytes())!=HISTORY[k]:
        raise ValueError(f'{k}: use the pinned MAG-015 file')
    a=np.load(path,allow_pickle=False)['a']
    rec=read(meta)
    assert rec['id']==k and rec['hashes']==[sha(np.ascontiguousarray(u).tobytes()) for u in a]
    cfg=read(Path(root)/'MAG-016'/'config.json')
    assert sha(json.dumps([cfg,rec['hashes'],rec['pose']],sort_keys=True).encode())==rec['key']
    return rec,a
def orientations(rec,a):
    # Lower X centre first. Resolve ties deterministically with the signed lateral coordinate.
    pts=[np.argwhere(u>0).mean(axis=0) for u in a[1:]]
    return sorted(range(2),key=lambda j:(pts[j][0],pts[j][2],j))
def build(root):
    items={}
    for k in [*N,*B,*HISTORY]:
        rec,a=source(root,k)
        items[k]=(rec,orientations(rec,a))
    def angles(k):return [items[k][0]['pose']['angles'][j] for j in items[k][1]]
    anchor=angles('S00');rows=[]
    def add(key,seq,mode,ab,label):
        ref,order=items[key];aa=[0.,0.]
        for j,t in zip(order,ab):aa[j]=t
        pos=deepcopy(ref['pose']);pos['angles']=aa
        token=sha(json.dumps([ref['key'],pos],sort_keys=True).encode())
        rows.append(dict(run_id=key+'_'+mode,id=key,group='history' if key in HISTORY else key[0],pair=seq,
                    mode=mode,angle_source=label,angle1_deg=aa[0],angle2_deg=aa[1],
                    low_X_core=order[0]+1,native=aa==ref['pose']['angles'],geometry_key=ref['key'],input_id=token))
    for k in HISTORY:add(k,0,'native',angles(k),k)
    for i,(n,b) in enumerate(zip(N,B),1):
        assert angles(b)==anchor
        for k in [n,b]:add(k,i,'common',anchor,'S00')
    for i,(n,b) in enumerate(zip(N,B),1):
        for k in [n,b]:add(k,i,'paired',angles(n),n)
    assert len(rows)==len(set(r['input_id'] for r in rows))==26
    return rows
def load_case(root,row):
    rec,a=source(root,row['id'])
    assert row['geometry_key']==rec['key']
    pose=deepcopy(rec['pose'])
    pose['angles']=[float(row['angle1_deg']),float(row['angle2_deg'])]
    assert sha(json.dumps([rec['key'],pose],sort_keys=True).encode())==row['input_id']
    return pose,a
def write_table(rows,p):
    with p.open('w',encoding='utf-8-sig',newline='') as file:
        wr=csv.DictWriter(file,fieldnames=list(rows[0]));wr.writeheader();wr.writerows(rows)
if __name__=='__main__':
    arg=argparse.ArgumentParser()
    arg.add_argument('experiments',type=Path)
    arg.add_argument('--out',type=Path,default=Path('plan_checked.csv'))
    opt=arg.parse_args()
    rows=build(opt.experiments)
    write_table(rows,opt.out)
    for r in csv.DictReader(opt.out.open(encoding='utf-8-sig')):
        p,arr=load_case(opt.experiments,r)
        assert arr.shape==(3,205,41,53)
    print('Verified 14 references and 26 case inputs. No dynamics run.')
