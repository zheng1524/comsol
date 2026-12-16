"""Time just the separate BDF diagnostic. Python does no dynamics."""
import subprocess,sys,json,time
from solve import HERE,BIN,digest
def execute(name):
    subprocess.run([sys.executable,"-B",str(HERE/"bdf_probe.py"),name],check=True)
    d=HERE/"local"/name
    results=dict(generator_sha256=digest(HERE/"bdf_probe.py"))
    for label,cmd,timeout in [("compile",["comsolcompile.exe","BdfProbe.java"],180),
               ("batch",["comsolbatch.exe","-np","1","-inputfile","BdfProbe.class","-nosave"],1200)]:
        start=time.perf_counter()
        with (d/(label+".log")).open("wb") as f:
            proc=subprocess.run([str(BIN/cmd[0]),*cmd[1:]],cwd=d,timeout=timeout,stdout=f,stderr=subprocess.STDOUT)
        results[label+"_s"]=time.perf_counter()-start
        results[label+"_code"]=proc.returncode
        lines=(d/(label+".log")).read_bytes().decode("gb18030","replace").splitlines()
        results["output"]=[s for s in lines if s.startswith("BDF ")]
        (d/"native.json").write_text(json.dumps(results,indent=2),encoding="utf8")
        if not (d/"BdfProbe.class").exists() or proc.returncode:
            print(*[s[:200] for s in lines[-12:]],sep="\n");break
    print(*results["output"],sep="\n")

if __name__=="__main__":execute(sys.argv[1])
