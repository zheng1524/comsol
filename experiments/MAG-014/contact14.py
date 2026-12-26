"""Short time diagnostics for the 019 impact. Preserve all original inputs and failed runs."""
from comsol_pair import *
from concurrent.futures import ThreadPoolExecutor
import traceback
HERE=PAIR/'landing'
HERE.mkdir(exist_ok=True)
def template(tag,dt,end,scheme):
    s=payload(tag,dt,end)
    # Extra time samples at the end of the baseline probe only.
    if scheme=='reference':
        assert end==.049625
        s=s.replace('"range(0,0.003,"+end+")"','"range(0,0.003,0.048) 0.049 0.0495 0.049625"')
    elif scheme=='void':
        s=s.replace('"(lam10*log(det10)-shear10)/det10"','"if(massD>0,(lam10*log(det10)-shear10)/det10,0)"')
    elif scheme in ['hg','hgvolume']:
        from hourglass14 import stabilize
        s=stabilize(s,scheme=='hgvolume')
    elif scheme=='mixed':
        from hourglass14 import mixed
        s=mixed(s)
    else:raise ValueError(scheme)
    # Retain nanometre displacements for a separate Q1 Jacobian audit.
    return s.replace('Math.round(a*1e6)','Math.round(a*1e9)')
def solve(tag,name,end,dt,scheme,full=False):
    w=LOC/name;dest=HERE/(name+'.json')
    if dest.exists():return read(dest)
    assert (full and end==.96) or (not full and 0<end<=.12)
    w.mkdir(exist_ok=True)
    src=template(tag,dt,end,scheme)
    (w/'Pair14.java').write_text(src,encoding='ascii')
    obj=dict(id=name,tag=tag,scheme=scheme,dt=dt,end=end,full=full,state='running',started=now(),source=hashlib.sha256(src.encode('ascii')).hexdigest(),input_file=filehash(LOC/(tag+'_gauss.npz')))
    put(dest,obj)
    try:
        for key,args in [('compile',['comsolcompile.exe','Pair14.java']),('batch',['comsolbatch.exe','-np','2','-inputfile','Pair14.class','-outputfile','pair.mph'])]:
            with (w/(key+'.log')).open('wb') as f:
                t=time.perf_counter()
                child=subprocess.Popen([str(BIN/args[0]),*args[1:]],cwd=w,stdout=f,stderr=subprocess.STDOUT,creationflags=subprocess.CREATE_NO_WINDOW)
                log('native',name,key,child.pid)
                put(w/'pid.json',dict(id=name,pid=child.pid,key=key,start=now()))
                code=child.wait()
                put(w/'pid.json',dict(id=name,pid=child.pid,key=key,exit=now(),code=code))
                obj[key]=dict(seconds=time.perf_counter()-t,exit_code=code)
                if code:raise RuntimeError((key,code))
                if key=='compile':assert (w/'Pair14.class').exists()
        rows=rawlogs(w)
        imp=[np.fromstring(t[11:],sep=' ') for t in rows if t.startswith('M14 IMPORT ')]
        assert len(imp)==9,'import incomplete'
        a=load(LOC/(tag+'_gauss.npz'))
        np.testing.assert_allclose(np.stack(imp)[:,1],a['tb'].sum(0),rtol=1.e-10)
        obj.update(max_table_error=max(v[2] for v in imp),mesh=[t for t in rows if t.startswith('M14 MESH')])
        assert obj['max_table_error']<1.e-12 and obj['mesh']==['M14 MESH 1370 961']
        if not any(l.startswith('M14 DONE') for l in rows):raise ValueError('no M14 DONE from transient solve')
        data=np.stack([np.fromstring(t[9:],sep=' ') for t in rows if t.startswith('M14 DATA ')])
        node=np.stack([np.fromstring(t[9:],sep=' ') for t in rows if t.startswith('M14 NODE ')])
        assert data.shape[1]==14 and np.isfinite(data).all() and node.shape==(len(data),1+3*len(a['x'])) and np.isfinite(node).all()
        assert abs(data[-1,0]-end)<1.e-9 and np.max(abs(node[:,0]-np.arange(len(node))))<.1
        if scheme!='reference':np.testing.assert_allclose(data[:,0],np.arange(round(end/.003)+1)*.003,atol=1.e-8)
        p=read(PAIR/(tag+'_mesh.json'))
        np.testing.assert_allclose(data[:,1]*1e6,p['mg'],rtol=2.e-5)
        np.testing.assert_allclose(data[0,5:7],np.sum(p['moment_Am2'],axis=0),rtol=2.e-5)
        x=data[:,2:5]*1000/data[:,1,None];sup=data[:,7]/data[:,1]/9.81
        u=node[:,1:].reshape(len(node),3,-1).transpose(0,2,1)
        assert abs(u).max()<2.e9
        pack(w/'q.npz',data=data,cm=x,ratio=sup,nm=u.astype('i4'))
        obj.update(frames=len(node),mass_mg=data[0,1]*1.e6,initial_cm=x[0],moment=data[0,5:7],peak_support=sup.max(),
            dilation=np.max(abs(data[:,12:14]*1e9/np.asarray(p['device_volumes'])-1),axis=0),state='done')
    except Exception as ex:
        obj.update(state='failure',reason=repr(ex)[:300])
        trace=rawlogs(w) or (w/'compile.log').read_bytes().decode('gb18030',errors='replace').splitlines()
        obj['messages']=[r[:220] for r in trace[-25:] if not r.startswith('M14 NODE') and 'workplace' not in r]
        traceback.print_exc()
    obj.update(finished=now());put(dest,obj)
    log('finished',name,obj['state'])
    return obj
if __name__=='__main__':
    runs={'reference':(SRC,'reference019',.049625,.001,'reference'),'void':(SRC,'void019',.075,.001,'void')}
    runs.update(hg=(SRC,'hg019',.09,.001,'hg'),hgA=(A,'hg019A',.09,.001,'hg'))
    runs.update(hv=(SRC,'hv019',.09,.001,'hgvolume'),hvA=(A,'hv019A',.09,.001,'hgvolume'))
    runs.update(mx=(SRC,'mx019',.09,.001,'mixed'),mxA=(A,'mx019A',.09,.001,'mixed'))
    with exclusive(),ThreadPoolExecutor(2) as pool:
        for row in pool.map(lambda a:solve(*runs[a]),sys.argv[1:]):print(row['id'],row['state'])
