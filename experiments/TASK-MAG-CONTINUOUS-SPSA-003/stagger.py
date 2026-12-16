"""Resume the exact locked controller, pacing fresh COMSOL process launches."""
import threading, time,sys
import batch,pilot
from resume import normalize
from solve import HERE,digest

def main():
    mode=sys.argv[1] if len(sys.argv)>1 else "full"
    if mode not in ("full","train"):raise ValueError(mode)
    stop=int(sys.argv[2]) if len(sys.argv)>2 else 100
    normalize()
    launch=threading.Lock()
    last=0.
    execute=batch.execute
    def paced(name,cases,root,cores):
        nonlocal last
        with launch:
            time.sleep(max(0,5-(time.monotonic()-last)))
            last=time.monotonic()
        if name=="D08_plus" and (root/"interruption"/name/"input.json").exists():
            pilot.must(pilot.load(root/"interruption"/name/"input.json")==cases,"different queued input")
        return execute(name,cases,root,cores)
    batch.execute=paced
    pilot.formal(HERE,dict(root=HERE/"local",out=HERE/"results",resume=True),stop,mode)

if __name__=="__main__":main()
