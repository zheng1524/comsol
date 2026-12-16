"""COMSOL driver. Each row creates a fresh Model, geometry, fields and time study."""
from pathlib import Path
import json,os,re,sys,time,subprocess,hashlib
import numpy as np
from mesh import build,moments
HERE=Path(__file__).resolve().parent
BIN=Path(os.environ.get("COMSOL_ROOT",r"D:\comsol\COMSOL61\Multiphysics"))/"bin"/"win64"
ZERO=[0.]*9
NOM=[.35,1.,1.,1.]
DEFAULT=dict(mode="robot",A=.5,period=.12,fpc=60,sub=2,cycles=4,kn=2e7,vr=.0005,visc=.8,
             load=1.2e6,sense=1.,fine=0,rhoinf=.5)
def case(id,z=ZERO,xi=NOM,**kw):
    if not re.fullmatch(r"[A-Za-z0-9_-]+",id):raise ValueError("unsafe id")
    s=DEFAULT|kw
    if s["mode"]=="strip":s.update(period=.005,fpc=200,sub=2,cycles=-3,visc=0.,kn=0.)
    if s["mode"]=="slider":s.update(cycles=0)
    return dict(id=id,z=list(z)+[0.]*(9-len(z)),xi=list(xi),**s)
def digest(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def fields(c):
    return build(c["z"],c["A"],c["fine"],c["mode"])
def generate(cases):
    methods=[];calls=[]
    for j,c in enumerate(cases):
        x,q,k,b=fields(c)
        z=c["z"]
        mu,es,em,B=c["xi"]
        T=c["period"];h=T/c["fpc"]
        p=[mu,12000*es,18000*em,.0001 if c["mode"]=="strip" else .0045*B,
           str(T)+"[s]",c["kn"],c["vr"],c["visc"],c["load"],c["sense"],
           *np.deg2rad([15*z[2],25*z[3],15*z[8]]),h,(4+c["cycles"])*T,h/c["sub"],c["rhoinf"]]
        # COMSOL quad order 00 10 01 11. Python retains CCW.
        s=" ".join(map(str,[len(x),len(q),len(b)-1,*((x*.001).ravel()),
                    *np.c_[q[:,[0,1,3,2]],k].ravel(),*np.c_[b[:-1],b[1:]].ravel()]))
        buf="new StringBuilder()"+''.join('.append("'+s[i:i+25000]+'")' for i in range(0,len(s),25000))+'.toString()'
        ps="new String[]{"+','.join(json.dumps(str(a)) for a in p)+"}"
        methods.append('static void job%d(){solve("%s","%s",%s,%s);}'%(j,c["id"],c["mode"],buf,ps))
        calls.append(('if(m!=null){ModelUtil.remove("Robot");m=null;} ' if j else '')+
          'try{job%d();} catch(Exception ex){out("FAIL "+ex.toString());ex.printStackTrace();}'%j)
    return (HERE/"Crawl.java.in").read_text("ascii").replace("@CASES@",'\n'.join(methods)).replace("@CALLS@",'\n'.join(calls))

def execute(batch,cases,root=HERE/"local",cores=2):
    if not re.fullmatch(r"[A-Za-z0-9_-]+",batch):raise ValueError("unsafe batch")
    d=Path(root)/batch
    d.mkdir(parents=True,exist_ok=False)
    t=time.perf_counter()
    (d/"input.json").write_text(json.dumps(cases,indent=2))
    (d/"Crawl.java").write_text(generate(cases),"ascii")
    rec=dict(geometry_s=time.perf_counter()-t,source_sha256=digest(d/"Crawl.java"),cores=cores,
             model_sha256=digest(HERE/"Crawl.java.in"))
    for label,cmd,timeout in [("compile",["comsolcompile.exe","Crawl.java"],180),
       ("batch",["comsolbatch.exe","-np",str(cores),"-inputfile","Crawl.class","-outputfile","case.mph"],2400)]:
        t0=time.perf_counter()
        with (d/(label+".log")).open("wb") as stream:
            proc=subprocess.Popen([str(BIN/cmd[0])]+cmd[1:],cwd=d,stdout=stream,stderr=subprocess.STDOUT)
            print(batch,label,proc.pid,time.strftime("%H:%M:%S"),flush=True)
            try:code=proc.wait(timeout=timeout)
            except subprocess.TimeoutExpired:
                subprocess.run(["taskkill","/PID",str(proc.pid),"/T","/F"],capture_output=True,timeout=30)
                code=-1
        rec[label+"_s"]=time.perf_counter()-t0
        rec[label+"_exit"]=code
        rec["wall_s"]=time.perf_counter()-t
        (d/"timing.json").write_text(json.dumps(rec,indent=2))
        if code or not (d/"Crawl.class").exists():
            print((d/(label+".log")).read_bytes().decode("gb18030","replace")[-1200:])
            break
    if (d/"batch.log").exists():
        lines=(d/"batch.log").read_bytes().splitlines()
        for a in lines:
            if a.startswith(b"S3 ") and len(a)<160:print(a.decode("gb18030","replace"))
    print(rec,flush=True)
    return d

if __name__=="__main__":
    presets={"strip":case("strip",mode="strip"),"slider":case("slider",mode="slider"),
             "off":case("off",xi=[.35,1,1,0]),"free":case("free",xi=[0,1,1,1]),"zero":case("zero")}
    execute(sys.argv[1],[presets[a] for a in sys.argv[2:]])
