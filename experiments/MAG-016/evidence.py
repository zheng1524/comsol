"""Compact, path-free solver evidence and exact regeneration of the Java inputs."""
from update import *
def source(label):
    r=rec(label)
    code,_=generate(r['name'],r['end'],r['mode'],r['dt'])
    if label in ('d01','d03','d04'):
        code=code.replace('    sa.set("tstepssens","fromforward");\n','')
        code=code[:code.index('    v("mx16"')]+'''    String objective="1000*c.tot16(c.massD*(x/1[m]+c.u))/c.tot16(c.massD)";
'''+code[code.index('    m.study("st").create("sn"'):]
        if label=='d01':code=code.replace('"bdforder","2"','"bdforder",2')
        if label=='d04':code=code.replace('common(tag).set("order","1")','common(tag).set("order",1)')
    assert hashlib.sha256(code.encode('ascii')).hexdigest()==r['code'],label
    return code

def evidence():
    lines=[];cases=[]
    for entry in ledger()['items']:
        label=entry['label'];r=rec(label)
        if r['state']=='reserved':continue
        src=WORK/label/'batch.log'
        if not src.exists():continue
        if 'log_hash' in r:assert filehash(src)==r['log_hash']
        seq=[]
        for t in raw(label):
            f=t.replace(' out ',' ').split()
            if len(f)==11 and f[0].isdigit() and f[8].isdigit():
                seq.append(dict(run=label,step=int(f[0]),time_s=float(f[1]),step_s=float(f[2]),res=int(f[3]),jac=int(f[4]),
                    sol=int(f[5]),order=int(f[6]),Tfail=int(f[7]),NLfail=int(f[8]),linErr=float(f[9]),linRes=float(f[10])))
            if t.startswith(('M16 PROPERTY','M16 FIELD','M16 SENS','M16 MESH','M16 IMPORT','M16 START','M16 SOLVED','M16 DONE','M16 VERSION','M16 LICENSE','M16 SCALAR','物理内存','求解的自由度','时间步进已完成','求解时间','瞬态求解器 (','总时间')):
                cases.append(dict(run=label,detail=t))
        lines+=seq
        if r['mode'].endswith('field') and r['state']=='solved':
            # fsens data before transformation by the dual basis, in raw octant order.
            a=np.stack([np.fromstring(t[8:],sep=' ') for t in raw(label) if t.startswith('M16 MAT ')])
            a=a[a[:,1]==a[:,1].max(),2:]
            pack(OUT/'adjoint'/(label+'_fsens.npz'),fsens=a)
    table('timesteps',lines);table('solver',cases)
    rows=[]
    for e in ledger()['items']:
        r=rec(e['label'])
        rows.append(dict(run=r['label'],design=r['name'],mode=r['mode'],end_ms=r['end']*1000,status=r['state'],
                         seconds=e.get('seconds'),start=r['start'],end=e.get('end'),sha256=r['code'],batch_hash=r.get('log_hash')))
    table('runs',rows)
def duration(tag):
    return next((r.get('seconds') for r in ledger()['items'] if r['label']==tag),None)
def pair_time(pair):
    m=[r for r in ledger()['items'] if r['label'] in [v['name'] for v in pair['arms']]]
    if len(m)!=2 or any('seconds' not in r for r in m):return None
    return max(r['epoch']+r['seconds'] for r in m)-min(r['epoch'] for r in m)
def metrics(label):
    r=audit(label);b=track(label)
    d=b['data'][160:-1];cm=b['cm'][160:];ratio=b['ratio'][160:-1]
    wx=(d[:,9].sum()/d[:,7].sum())*1000
    return dict(run=label,D=r['values'][0],cycles=r['cycles'],mean_phases=r['phases'],roll_deg=r['roll_deg'],Znet_mm=r['net_side'],
        peak_side_mm=r['peak_side'],min_J=r['J_min'],dense_J=[r['min_material'],r['max_material']],millis_min_J=r['min_at_ms'],
        mean_support=r['mean_support'],peak_support=r['peak_support'],low_x_fraction=d[:,8].sum()/d[:,7].sum(),load_x_reference_mm=wx,
        backtrack_mm_per_cycle=np.mean(r['backtrack']),slip_mm_per_cycle=np.mean(r['slip']),weak=r['weak_frames'],rigid_max_mm=r['peak_shape'],
        valid=r['ok'],failed=r['failed'],sec=duration(label))
if __name__=='__main__':
    for label in sys.argv[1:]:
        path=LOC/'regenerated'/label/'Robot16.java'
        write(path,source(label));print(label,filehash(path))
