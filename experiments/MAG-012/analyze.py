"""Offline only. No search import of these functions. Material stations in increasing reference X."""
import csv,io
from functools import lru_cache
from comparison import *
from decompose import analyze as decompose
from scipy.sparse import csr_matrix

def table(name,rows):
    if not rows:return
    cols=list(dict.fromkeys(k for r in rows for k in r))
    s=io.StringIO();w=csv.DictWriter(s,fieldnames=cols,lineterminator='\n');w.writeheader()
    for row in rows:
        w.writerow({k:json.dumps(v,default=native,ensure_ascii=False) if isinstance(v,(list,dict,np.ndarray,tuple)) else v for k,v in row.items()})
    write(OUT/(name+'.csv'),s.getvalue())
def read_table(name):
    with (OUT/(name+'.csv')).open(encoding='utf8',newline='') as f:return list(csv.DictReader(f))
def designs(tag):
    p=P/(tag+'.json')
    if p.exists():return read(p)['z']
    if tag.endswith(('_fdP','_fdM')):
        base=tag[:-4];d=get(base)['z']
        h=read(OUT/'plans'/(base+'_fd.json'))['h']
        d['local_step']=dict(plan=base+'_gradient',fd=h*(1 if tag.endswith('P') else -1))
        return d
    return read(OUT/'plans'/(tag+'.json'))['design']
@lru_cache(4)
def fields(tag):
    d=designs(tag)
    path=LOC/('surface_'+tag+'.npz')
    key=digest([physics,d,fingerprint('shape comparison')])
    if path.exists():
        q=load(path)
        if str(q['key'])==key:return list(q['a'])
    a=reconstruct(d)
    pack(path,False,key=key,a=a)
    return a

def material_points(tag):
    f=fields(tag)[0];p=XYZ[(f>0).ravel()]
    v=np.linspace(p[:,0].min(),p[:,0].max()+1e-6,17)
    mid=[]
    for a,b in zip(v,v[1:]):
        u=p[(p[:,0]>=a)&(p[:,0]<b)]
        mid.append(u[np.argmin(((u-u.mean(0))**2).sum(1))])
    return np.array(mid),v
def matrix(q,p):
    n=q['n'];ids=q['ids']
    if len(n)==3:return transfer(n,ids,p)
    a=(p[:,:2]-LO[:2])*n/(HI-LO)[:2]
    base=np.floor(a).astype(int)
    corners=grid([[0,1]]*2)
    idx=np.ravel_multi_index((base[:,None]+corners).transpose(2,0,1),n+1)
    loc=np.full(np.prod(n+1),-1);loc[ids]=np.arange(len(ids))
    w=np.where(corners,a[:,None]-base[:,None],1-a[:,None]+base[:,None]).prod(2)
    ix=loc[idx];assert not np.any((ix<0)&(w>1e-8))
    return csr_matrix((w.ravel(),ix.clip(0).ravel(),np.arange(len(p)+1)*4),shape=(len(p),len(ids)))
def reference_nodes(q):
    return grid([np.linspace(a,b,k+1) for a,b,k in zip(LO,HI,q['n'])])[q['ids']]
def markers(q,p,d):
    mat=matrix(q,p);dim=len(q['n'])
    pos=np.stack([mat@x for x in q['x']])
    for j,dist in enumerate(rigid(p,d['Q'])[:2]):
        take=dist<=0
        if not take.any():continue
        u=p[take]-d['Q'][j]
        r=q['R'][:,j]
        if dim==3:pos[:,take]=r[:,None,0]+np.einsum('ni,tji->tnj',u,r[:,3:])
        else:
            c=np.cos(r[:,2]);s=np.sin(r[:,2])
            rot=np.array([[c,-s],[s,c]]).transpose(2,0,1)
            pos[:,take]=r[:,None,:2]+np.einsum('ni,tji->tnj',u[:,:2],rot)
    return pos

def segment(tag,t,info):
    q=trajectory(t)
    mid,edges=material_points(tag)
    u=markers(q,mid,designs(tag))
    dp=np.diff(u[:,:,:2],axis=1)
    angle=np.unwrap(np.arctan2(dp[:,:,1],dp[:,:,0]),axis=1)
    k=np.diff(angle,axis=1)/np.diff(edges).mean()
    k=np.pad(k-k[:1],((0,0),(1,1)),mode='edge')
    nodal=reference_nodes(q)
    group=np.clip(np.searchsorted(edges,nodal[:,0])-1,0,15)
    force=q['pressure'].astype(float)@np.eye(16)[group]
    total=force.sum(1)
    share=np.divide(force,total[:,None],out=np.full_like(force,np.nan),where=total[:,None]>.01*(q['mass'].sum()+1302)*G0)
    left=share[:,:8].sum(1)
    pack(OUT/'sections'/(t+'.npz'),mid=mid,positions=u.astype('f'),kappa=k.astype('f'),force=force.astype('f'),share=share.astype('f'))
    if len(u)!=321:return None,[dict(tag=t,wave_status='interrupted',frames=len(u))]
    x=q['cm'][160:,0];w=left[160:]
    waves=[];cycles=None
    for pair,(i,j) in enumerate([(3,12),(4,11)]):
        l=u[160:,i,0];r=u[160:,j,0]
        ok=info['numeric'] and np.min(r-l)>0 and not info.get('flipped')
        # Only exact full replay with zero checkpoint residual documents a repeat floor.
        a=OUT/'adjoint'/(t+'.json')
        floor=a.exists() and read(a)['checkpoint_error']<1e-10
        result=decompose(x,40,l,r,w,floor_L=.002 if floor else None,floor_w=1.e-6 if floor else None) if ok else decompose(x,40)
        if not ok:result['wave_status']='invalid_or_reversed'
        rec={key:v for key,v in result.items() if key not in ('cycles','means')}
        if 'D_deg' in rec:
            phase=[o.get('D_deg') for o in result['cycles']]
            stable=None not in phase and np.ptp(np.unwrap(np.deg2rad(phase)))<np.pi/4
            rec.update(stable=bool(stable),cycle_deg=phase)
            if not stable:
                rec['wave_status']='cycle_phase_unstable'
                rec.pop('D_deg')
        waves.append(dict(tag=t,stations=f'{i+1}/{j+1}',Lref=mid[i],Rref=mid[j],**rec))
        if not pair:
            cycles=result['cycles']
            if ok:
                table('scored/'+t,[dict(frame=h,x_cm_mm=a,x_L_mm=b,x_R_mm=c,w_left=e if np.isfinite(e) else None)
                    for h,(a,b,c,e) in enumerate(zip(x,l,r,w))])
    return cycles,waves

def runs():
    for r in sorted(P.glob('*.json')):
        a=read(r)
        for g,info in a.get('runs',{}).items():yield a['id'],a['id']+'_2'+g,g,0,info
    for p in sorted((OUT/'solid').glob('*.json')):
        a=read(p);yield a['id'],p.stem,a['ground'],a['tilt'],a

def distance(tags):
    if len(tags)<2:return dict(n=len(tags))
    out=dict(n=len(tags));sets=[]
    for t in tags:
        a=fields(t)
        x=XYZ[(a[0]>0).ravel()].mean(0)
        # Translate only, nearest 0.5 mm lattice (all centroids share a common target).
        offset=np.rint((x-[50,9,0])/H).astype(int)
        sets.append([np.ravel_multi_index((np.argwhere(v)-offset+[150,60,60]).T,(501,170,180))
               for v in [a[0]>0,np.maximum.reduce(a[1:])>0]])
    for j,k in enumerate(['shell','magnet']):
        dist=np.full((len(tags),len(tags)),np.inf)
        for i,a in enumerate(sets):
            for l,b in enumerate(sets[:i]):
                dist[i,l]=dist[l,i]=1.-2*len(np.intersect1d(a[j],b[j],assume_unique=True))/(len(a[j])+len(b[j]))
        out[k]=dict(q25_50_75=np.percentile(dist[np.triu_indices(len(tags),1)],[25,50,75]),
                    nearest=dict(zip(tags,dist.min(1))),nearest_median=np.median(dist.min(1)))
    return out

def deltas(a,b):
    first=fields(a);last=fields(b);rows=[]
    mapping=correspondence(first,last)
    if not mapping['matched']:return [dict(base=a,trial=b,match=False)]
    for i,(x,y) in enumerate(zip([first[0],*[first[j+1] for j in mapping['old_for_new']]],last)):
        old,new,same=[volume(u) for u in (x,y,np.minimum(x,y))]
        r=dict(base=a,trial=b,index=i,match=True,before=old,after=new,add=new-same,remove=old-same)
        if i:
            r.update(residual(x,y))
            r['hard_centroid_before']=XYZ[(x>0).ravel()].mean(0)
            r['hard_centroid_after']=XYZ[(y>0).ravel()].mean(0)
            r['hard_centroid_delta']=r['hard_centroid_after']-r['hard_centroid_before']
        rows.append(r)
    return rows

def offline():
    progress=read(OUT/'progress.json')
    records=[get(t) for t in progress['completed']]
    notes={q['id']:q for q in progress['decisions']}
    init=[a['id'] for a in records if a['n']<32 and a['geometry']['ok']]
    last=[v for arc in progress['archive'].values() for v in arc.values()]
    flat=[];geo=[];bad=[]
    for row in records:
        a=row['geometry'];s=notes[row['id']]
        info={k:row[k] for k in ['id','parent','root','seed','n','depth','op','state','seconds','numeric','eligible','J']}
        info.update(cell=s['cell'],kept=s['kept'],final=row['id'] in last,geometry=a['reason'],cores=a.get('count'),
                    matched=row.get('mapping',{}).get('matched'),merge=row.get('mapping',{}).get('merge'),split=row.get('mapping',{}).get('split'))
        flat.append(info)
        if not a['ok']:bad.append(info);continue
        pieces=a['pieces'];overlap=[];offset=[]
        for i,p in enumerate(pieces):
            for u in pieces[:i]:
                overlap.append(min(p['hi'][0],u['hi'][0])-max(p['lo'][0],u['lo'][0]))
                offset.append(abs(p['center'][1]-u['center'][1]))
        z=row['z']
        geo.append(dict(id=row['id'],root=row['root'],seed=row['seed'],cell=s['cell'],count=len(pieces),initial=row['n']<32,
          length=a['spans'][0],height=a['spans'][1],width=a['spans'][2],pieces=pieces,volume=a['cores'],gel=a['gel'],mass=a['mg'],
          diffuse_mass=row['model_info']['mg'],angles=z['angles'][:len(pieces)],battery=z['Q'][0],pcb=z['Q'][1],
          x_overlap=max(overlap) if overlap else None,dy=max(offset) if offset else None,
          device_x_overlap=14-abs(z['Q'][0][0]-z['Q'][1][0]),min_gap=a['min_gap']))
    table('candidates',flat);table('rejections',bad);table('geometry',geo)
    info=dict(initial=distance(init),archive=distance(last),initial_ids=init,elites=last)
    put(OUT/'diversity.json',info)
    cycles=[];waves=[];motion=[];byrun={}
    for tag,t,g,tilt,data in runs():
        row={k:data.get(k) for k in ('D','cycles','movement','spread','air_ms','repeat','numeric','usable','legacy','det','penetration','hard_peak','slips','flipped','roll_peak','drift','issues','steps')}
        motion.append(dict(tag=t,design=tag,ground=g,tilt=tilt,**row))
        cache=LOC/('analysis_'+t+'.json')
        key=digest([fingerprint('analyze decompose'),data,(OUT/'adjoint'/(t+'.json')).exists()])
        if cache.exists() and read(cache)['key']==key and (OUT/'sections'/(t+'.npz')).exists():
            old=read(cache);c,w=old['cycles'],old['waves']
        else:
            c,w=segment(tag,t,data)
            put(cache,dict(key=key,cycles=c,waves=w))
        waves+=w
        if c is None:continue
        byrun[t]=c
        cycles+=[dict(tag=t,numeric=data['numeric'],**r) for r in c]
    table('motion',motion);table('quarters',cycles);table('waves',waves)
    differences=[];material=[]
    pairs=[(q['base'],q['child']) for q in read(OUT/'follow.json')]
    for b in read(OUT/'qualified.json')['accepted']:
        path=OUT/'plans'/(b+'.json')
        if path.exists():pairs.extend((b,p) for p in read(path)['planned'])
    for a,b in pairs:
        material+=deltas(a,b)
        for suffix in ['_2H','_2L','_3H','_3L']:
            if any(t+suffix not in byrun for t in [a,b]):continue
            for v,u in zip(byrun[a+suffix],byrun[b+suffix]):
                diff={k:u[k]-v[k] for k in v if k in u and k.endswith('_mm')}
                assert abs(sum(diff['q%d_mm'%i] for i in range(1,5))-diff['J_mm'])<1e-8
                assert abs(diff['forward_mm']-diff['retreat_mm']-diff['J_mm'])<1e-8
                differences.append(dict(base=a+suffix,trial=b+suffix,cycle=v['cycle'],**diff))
    table('differences',differences);table('material',material)
    log('offline',len(records),len(motion),len(cycles),len(waves))
if __name__=='__main__':offline()
