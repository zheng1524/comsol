"""Mass-weighted non-rigid motion. No additional dynamics. All lengths in mm."""
from base18 import *
def residual(u,x,w,origin):
    # Proper Kabsch rigid alignment at every output time to one reference frame.
    a=x+u[origin]
    a=a-w@a
    values=[]
    for block in range(0,len(u),48):
        y=x+u[block:block+48]
        b=y-(w@y)[:,None,:]
        U,s,V=np.linalg.svd(b.transpose(0,2,1)@(a*w[:,None]))
        U[:,:,2]*=np.linalg.det(U@V)[:,None]
        R=U@V
        err=b-a@R.transpose(0,2,1)
        values.extend(np.sqrt((err**2).sum(axis=-1)@w))
    v=np.array(values)
    assert np.isfinite(v).all() and v[origin]<1.e-7
    return v
def record(n,m):
    d=OUT/'deformation';d.mkdir(exist_ok=True)
    dest=d/(n+'.csv');audit=d/(n+'.json')
    if dest.exists() and audit.exists():
        data=read(audit)
        assert data['source']==m['timing']['log_sha'] and data['sha']==sha(dest)
        if data['method']==sha(Path(__file__)):return data['cycles']
    root=TMP/'native'/n
    if not (root/'motion.npz').is_file():return []
    with np.load(root/'motion.npz') as f:z=f['u']
    g=load(root/'input.npz')
    spec=read(OUT/'native'/(n+'.json'))
    assert spec['mesh_sha']==sha(root/'input.npz')
    x=g['x'];w=g['mass']/g['mass'].sum()
    assert w.min()>=0 and abs(w.sum()-1)<1.e-10
    u=z.reshape(len(z),3,-1).transpose(0,2,1)*1.e-6
    tr=np.genfromtxt(OUT/'traces'/(n+'.csv'),names=True,delimiter=',')
    np.testing.assert_allclose(w@(u+x),np.stack([tr[k] for k in 'XYZ'],axis=1),atol=1.e-6,rtol=0)
    T=m['rig']['T']
    r=residual(u,x,w,0)
    ref=residual(u,x,w,2*T)
    first=np.zeros_like(r)
    cycles=[]
    for i in range(0,len(u)-1,T):
        val=residual(u[i:i+T+1],x,w,0)
        first[i:i+T]=val[:-1]
        if i<2*T:continue
        c=tr[i:i+T+1]
        def diff(k):return c[k][-1]-c[k][0]
        cycles.append(dict(case=n,level=m['level'],cycle=i//T-1,h=m['rig']['h'],period=T,
            included=not bool(m['fail']),scored=(m['level']=='L' or i>=4*T),body_X=diff('bx'),body_Z=diff('bz'),
            bend_peak=val.max(),bend_peak_ms=int(val.argmax()),bend_end=val[-1],
            bend_rms=np.sqrt(np.mean(val[:-1]**2)),rest_peak=r[i:i+T+1].max(),load_peak=c['N_by_W'].max(),
            roll_peak=abs(c['roll']).max(),yaw_delta=diff('yaw')))
    first[-1]=val[-1]
    savecsv(dest,[dict(ms=i,from_rest_mm=r[i],from_drive_mm=ref[i],from_cycle_mm=first[i]) for i in range(len(r))])
    put(audit,dict(case=n,source=m['timing']['log_sha'],sha=sha(dest),method=sha(Path(__file__)),cycles=cycles))
    return cycles
def report(metrics):
    table=[]
    for n,m in metrics.items():
        if m.get('solved'):table+=record(n,m)
    if not table:return []
    savecsv(OUT/'cycle_deformation.csv',table)
    doc=['','## 运动中的非刚性形变','',
        '用全质量节点权重，逐帧扣除相对本周期起点的最佳刚体平移和旋转。表内为剩余位移的均方根峰值与周末残余，单位 mm。该量包括弯曲、扭转、压缩和伸长，不能等同于设计表面改动或材料应变。[全部周期](results/cycle_deformation.csv) · [逐帧量](results/deformation/)','',
        '| 算例 | 周期 | 形变峰值 | 周期末残余 | 机体净 X | 机体净 Z | 载荷峰值 / 自重 |','|---|---:|---:|---:|---:|---:|---:|']
    sel=[x for x in table if x['case'] in ('L00','L01','L02','L05','HA','HB')]
    if (OUT/'lock.json').exists():
        lock=read(OUT/'lock.json')
        sel.extend([v for v in table if v['case'] in [lock['ref'],lock['base']] and v not in sel])
    for v in sel:
        doc.append('| {case} | {cycle} | {bend_peak:.4f} | {bend_end:.4f} | {body_X:+.4f} | {body_Z:+.4f} | {load_peak:.2f} |'.format(**v))
    doc+=['','改变球心位置会同时改变驱动与接触，跨工况的形变和位移只作描述性比较。评价优化步幅要看冻结驱动、角度和亲本后的同向尺度试验。']
    from evidence18 import deformation_figure
    doc+=deformation_figure(metrics,table)
    if (OUT/'updates.csv').exists() and (OUT/'lock.json').exists():
        base=read(OUT/'lock.json')['base']
        def avg(n):
            v=[u for u in table if u['case']==n and u['scored']]
            if not v:return {}
            return {t:np.mean([a[t] for a in v]) for t in ['bend_peak','bend_end','bend_rms','load_peak']}
        linked=[]
        for p in rows(OUT/'updates.csv'):
            v=avg(p['name']);w=avg(p['parent'])
            if v and w:linked.append(dict(**p,**v,**{'delta_'+k:v[k]-w[k] for k in v}))
        if linked:
            savecsv(OUT/'coupling.csv',linked)
            doc+=['','[每次实测改形、动态形变及净步长变化的配对记录](results/coupling.csv)']
            for b in 'AB':
                samples=[v for v in linked if v['branch']==b and v['parent']==base and v['role']=='joint' and v['name'][1:3]=='01']
                if not samples:continue
                doc+=['',b+' 分支的设计位移 RMS、动态形变峰值变化、目标步长变化依次为','',
                       '| 试探 | 设计 RMS μm | 形变峰值变化 μm | 目标步长变化 μm/周期 | 结果 |','|---|---:|---:|---:|---|']
                for v in samples:
                    y=float(v['delta_x']) if b=='A' else float(v['delta_z'])*read(OUT/'lock.json')['sign']
                    doc.append(f"| {v['name']} | {float(v['local_um']):.3f} | {1000*v['delta_bend_peak']:+.3f} | {1000*y:+.3f} | {v['status']} |")
    return doc
