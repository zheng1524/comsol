"""COMSOL 6.1 broker. Independent 3-D solids; no calls into the optimizer."""
from fem import build
from lab import *
import subprocess,hashlib
BIN=Path(os.getenv('COMSOL_ROOT',r'D:\comsol\COMSOL61\Multiphysics'))/'bin'/'win64'
NATIVE=OUT/'fem'
def payload(tag,step,end):
    xyz,e,mat,f,info=build(tag)
    text=['%d %d %d %.10g %.10g'%(len(xyz),len(e),len(f),step,end)]
    text+=['%.17g %.17g %.17g'%tuple(x) for x in xyz/1000]
    text+=[' '.join(map(str,[*p,m])) for p,m in zip(e,mat)]
    text+=[' '.join(map(str,a)) for a in f]
    return ' '.join(text),info

def extract(w,label,info,end):
    lines=(w/'batch.log').read_bytes().decode('gb18030',errors='replace').splitlines()
    data=np.array([np.fromstring(s[9:],sep=' ') for s in lines if s.startswith('M10 DATA ')])
    nodes=np.array([np.fromstring(s[9:],sep=' ') for s in lines if s.startswith('M10 NODE ')])
    if not any('M10 DONE' in s for s in lines):raise RuntimeError('no complete result, see '+str(w))
    assert data.shape==(round(end/.003)+1,15) and nodes.shape==(len(data),1+3*info['vertices'])
    assert np.allclose(data[:,0],np.arange(len(data))*.003,atol=1e-9)
    assert np.isfinite(data).all() and np.isfinite(nodes).all()
    assert max(abs(data[:,1]*1e6-info['mass_mg']))<.001
    assert max(abs(data[0,5:7]-info['signed_moment_Am2']))<1e-6
    assert max(data[:81,7]**2)<1e-14 and max(abs(data[81:,7]))>1.e-10
    assert abs(data[80,10]/(data[80,1]*9.81)-1)<.15
    assert data[:,14].max()<1.e-9
    disp=nodes[:,1:].reshape(len(nodes),3,-1).transpose(0,2,1)
    assert np.max(abs(disp))<32000
    cm=data[:,2:5]*1000/data[:,1,None]
    np.savez_compressed(NATIVE/(label+'.npz'),raw=data,cm=cm,displacement=disp.astype('i2'))
    return dict(mg=1e6*data[0,1],settled_support=data[80,10]/(data[80,1]*9.81),
        torque_peak_uNm=abs(data[:,7]).max()*1e6,bay_dilation=max(abs(data[:,9]/data[:,8]-1)),
        x_start=cm[0,0],x_settled=cm[80,0],x_end=cm[-1,0],frames=len(data))

def source(s):
    return (ROOT/'Volume.java').read_text('ascii').replace('// INPUT','\n'.join(
        's.append("'+s[i:i+15000]+'");' for i in range(0,len(s),15000)))

def run(label,tag,step=.001,end=.96):
    w=LOC/label
    record=NATIVE/(label+'.json')
    if record.exists() and read(record)['state']=='completed':return
    if end>.95:
        cases=[p for p in NATIVE.glob('*.json') if read(p).get('end',0)>.95]
        assert len(cases)<3 and not record.exists()
    w.mkdir(exist_ok=False,parents=True)
    s,info=payload(tag,step,end)
    put(NATIVE/(tag+'_mesh.json'),info)
    src=source(s)
    (w/'Volume.java').write_text(src,encoding='ascii')
    rec=dict(tag=tag,step=step,end=end,state='starting',start=stamp(),pid=os.getpid(),
             source_sha256=hashlib.sha256(src.encode()).hexdigest())
    put(record,rec)
    try:
        for key,args in [('compile',['comsolcompile.exe','Volume.java']),
                ('batch',['comsolbatch.exe','-np','3','-inputfile','Volume.class','-outputfile','final.mph'])]:
            t=time.perf_counter()
            with (w/(key+'.log')).open('wb') as f:
                p=subprocess.Popen([str(BIN/args[0]),*args[1:]],stdout=f,stderr=subprocess.STDOUT,cwd=w,
                                   creationflags=getattr(subprocess,'CREATE_NO_WINDOW',0))
                rec.update(state=key,child=p.pid);put(record,rec)
                log(label,key,p.pid)
                status=p.wait()
            rec[key+'_seconds']=time.perf_counter()-t
            if status!=0:raise RuntimeError((key,status))
            if key=='compile' and not (w/'Volume.class').exists():raise RuntimeError('class not created')
        rec.update(extract(w,label,info,end))
        rec.update(state='completed',finish=stamp())
        put(record,rec)
        log('COMSOL complete',label,rec)
    except Exception as e:
        rec.update(state='failed',reason=str(e),finish=stamp())
        put(record,rec)
        raise
if __name__=='__main__':
    if sys.argv[1]=='pair':
        for tag in ('U0_0','U0_3'):run(tag,tag)
    elif sys.argv[1]=='half':
        # One reserve only, first resolve a sign discrepancy. Otherwise
        # inspect the larger discrepancy in net stride at half the step.
        comparison=read(OUT/'comparison.json')
        checks=comparison['checks']
        pick=max(('U0_0','U0_3'),key=lambda t:(not checks[t]['direction'],checks[t]['abs_error']))
        note=OUT/'reserve.json'
        if not note.exists():
            put(note,dict(tag=pick,reason='direction then absolute J error',step=.0005,chosen=stamp()))
        assert read(note)['tag']==pick
        run(pick+'_half',pick,.0005)
    else:run(sys.argv[1],'U0_0',.001,.270)
