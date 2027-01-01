"""Central directional derivatives for a future search, with no proposal generation or solver.
Tested on archived MAG-019 data only. Coordinates are offsets from one parent.
"""
import numpy as np
from pathlib import Path
import json

def fit_pairs(at, probes, floors, curvature=.5):
    """Never substitute a one-sided inverse for a missing direction.

    Each key maps to (plus, minus), each a dict with offset, y, ok, and name.
    The caller must match field/mesh/parent before passing response pairs.
    Test the midpoint offset separately for each response. Retain only the
    measured subspace. No gradient is provided for an unobserved direction.
    """
    v=np.array(at,float);floor=np.array(floors,float)
    assert v.shape==floor.shape and np.all(np.isfinite(v)) and np.all(floor>0)
    valid=[];D=[];Y=[];excluded={};details={}
    for label,(p,m) in probes.items():
        if not p or not m or not p['ok'] or not m['ok']:
            excluded[label]='missing_or_invalid_sign'
            continue
        dp,dm=np.array(p['offset'],float),np.array(m['offset'],float)
        if (dp.ndim!=1 or dp.shape!=dm.shape or np.linalg.norm(dp)<1e-12 or
                not np.allclose(dp,-dm,atol=1.e-10,rtol=1.e-9) or (D and dp.shape!=D[0].shape)):
            excluded[label]='not_matched_about_parent'
            continue
        yp,ym=np.array(p['y'],float),np.array(m['y'],float)
        if yp.shape!=v.shape or ym.shape!=v.shape or not np.isfinite(np.r_[yp,ym,dp]).all():
            excluded[label]='nonfinite_or_shape'
            continue
        odd=(yp-ym)/2
        even=(yp+ym)/2-v
        scale=np.maximum(abs(odd),floor)
        quality=abs(even)/scale
        usable=quality<=curvature
        D.append(dp);Y.append(odd);valid.append(usable)
        details[label]=dict(plus=p['name'],minus=m['name'],radius=float(np.linalg.norm(dp)),
            odd=odd.tolist(),midpoint_shift=even.tolist(),relative_curvature=quality.tolist(),
            usable=usable.tolist())
    post=dict(at=v.tolist(),excluded=excluded,measured=details,cutoff=curvature,
              full_pair_rank=int(np.linalg.matrix_rank(D)) if D else 0,models=[])
    for k in range(len(v)):
        good=[i for i,mask in enumerate(valid) if mask[k]]
        if not good:
            post['models'].append(None);continue
        U=np.array([D[i] for i in good]);b=np.array([Y[i][k] for i in good])
        g,_,rank,s=np.linalg.lstsq(U,b,rcond=1.e-7)
        if rank!=len(good) or s[0]/s[-1]>1e4:
            post['models'].append(None);continue
        post['models'].append(dict(rank=int(rank),pair_offsets=U.tolist(),g_projected=g.tolist()))
    return post

def predict(fit,k,offset,limits=(-np.inf,np.inf)):
    """Only interpolate inside the convex hull of the retained +/- probes."""
    model=fit['models'][k]
    if model is None:raise ValueError('re-probe at smaller paired radius')
    U=np.array(model['pair_offsets'])
    q=np.asarray(offset,float)
    coeff=np.linalg.lstsq(U.T,q,rcond=1.e-7)[0]
    if not np.allclose(U.T@coeff,q,atol=1e-10,rtol=1e-9) or abs(coeff).sum()>1+1e-8:
        raise ValueError('outside tested subspace or radius')
    y=fit['at'][k]+np.array(model['g_projected'])@q
    if not limits[0]<=y<=limits[1]:raise ValueError('unphysical prediction')
    return float(y)

def test():
    # Unit and algebra checks only.
    def row(offset,y):return dict(name='unit',ok=True,offset=offset,y=y)
    p=dict(a=(row([.5,0],[2.,1.]),row([-.5,0],[0.,1.])),
           b=(row([0,.25],[1.,2.]),row([0,-.25],[1.,0.])))
    f=fit_pairs([1.,1.],p,[.01,.01])
    assert predict(f,0,[.2,.0])==1.4 and predict(f,1,[0.,.25])==2.
    del p['b']
    f=fit_pairs([1.,1.],p,[.01,.01])
    for z,lim in [([0.,.1],(0,5)),([.55,0],(0,5)),([.25,0],(0,1))]:
        try:predict(f,0,z,lim)
        except ValueError:continue
        raise AssertionError('extrapolation')
    p['a'][1]['ok']=False
    assert fit_pairs([1.,1.],p,[.01,.01])['models']==[None,None]

def archived_regression():
    import csv
    root=Path(__file__).resolve().parent
    old=root.parent/'MAG-019'/'results'
    def read(p):return json.loads(p.read_text('utf8'))
    base=read(old/'native/W1.json')['spec']
    s=read(old/'choices/slopes.json')
    with (old/'motion.csv').open(encoding='utf8') as f:
        d={v['name']:v for v in csv.DictReader(f) if v['window']=='late'}
    keys=['forward','left','world_x','world_y']
    def values(n):return [float(d[n][k]) for k in keys]
    def point(n):
        spec=read(old/'native'/(n+'.json'))['spec']
        for k in ('rig','level','root','pose','driven','solver','step_ms'):
            assert spec[k]==base[k]
        return dict(name=n,offset=read(old/'plans'/(n+'.json'))['shape'],
                    y=values(n),ok=n in s['usable'])
    pairs={k:(point(k+'p'),point(k+'m')) for k in ['G0','G1','G2','G3']}
    f=fit_pairs(values('W1'),pairs,[.05]*4)
    assert f['full_pair_rank']==2 and set(f['excluded'])=={'G1','G3'}
    assert f['models'][0] is None and f['models'][1] is None
    f.update(archive='MAG-019',response=keys,baseline='W1',units='mm/cycle',floor=.05,
             action='request paired resampling before prediction; no new probes')
    (root/'results/paired_regression.json').write_text(json.dumps(f,indent=2)+'\n',encoding='utf8')
    print('old rank',s['rank'],'pair rank',f['full_pair_rank'],'excluded',f['excluded'])
    for name,r in f['measured'].items():print(name,'midpoint / odd',np.round(r['relative_curvature'],3))
if __name__=='__main__':test();archived_regression()
