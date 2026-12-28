"""Run in isolation so that the MAG-017A loader uses its own frozen imports."""
from pathlib import Path
import sys
BROOT=Path(__file__).resolve().parent
SRC=BROOT.parent/'MAG-017A'/'preserved'
sys.path.insert(0,str(SRC))
from bind17 import inputs,rows,read,filehash,put,digest,CFG,sha,np
def main():
    spec=read(BROOT/'protocol.json')
    assert CFG==read(BROOT/'config.json')
    saved=read(SRC/'study/preflight.json')
    sealed={p:h for h,p in (x.split('  ',1) for x in (SRC/'manifest.sha256').read_text().splitlines())}
    results={}
    for tag,rid in spec['seeds'].items():
        row=next(x for x in rows() if x['run_id']==rid)
        pos,a,rec,mid=inputs(row)
        selected=['plan_all.csv','bind17.py','config.json']+[f"inputs/{row['id']}."+x for x in ('npz','json')]
        for p in selected:assert filehash(SRC/p)==sealed[p]
        u=read(SRC/'study/results'/(rid+'.json'))
        assert u['model_id']==saved['model'][rid] and u['input_id']==row['input_id'] and u['status']=='pass'
        assert digest([rec['key'],pos])==row['input_id']
        if tag in 'BN':assert pos['angles']!=rec['pose']['angles']
        results[tag]=dict(id=tag+'0',row=row,pose=pos,original_geometry_angles=rec['pose']['angles'],
            hashes=rec['hashes'],geometry=rec['geometry'],center=mid,key=digest([CFG,rec['hashes'],pos]),
            initial_id=row['input_id'],files={p:sealed[p] for p in selected})
    path=BROOT/'study'/'seeds.json'
    if path.exists():assert digest(read(path))==digest(results)
    else:put(path,results)
    for k,r in results.items():print(k,r['row']['run_id'],r['pose']['angles'],r['geometry']['cores'],r['initial_id'])
if __name__=='__main__':main()
