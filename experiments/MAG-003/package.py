"""Two local ZIPs. Keep only the required legacy inputs, not other projects or environments."""
from pathlib import Path
import json
from hashlib import sha256
from zipfile import ZipFile,ZIP_DEFLATED
ROOT = Path(__file__).resolve().parent
BASE = ROOT.parents[1]
OUT = ROOT/"output"
OLD = ROOT.parent/"TASK-MAG-DISTRIBUTION-CRAWLING-PILOT-002"

def digest(path):
    return sha256(path.read_bytes()).hexdigest()

def pack(name,files):
    path = OUT/name
    expected = {arc:digest(p) for arc,p in sorted(files.items())}
    with ZipFile(path,"w",ZIP_DEFLATED,compresslevel=6) as z:
        for arc,p in sorted(files.items()):
            z.write(p,arc)
        z.writestr("SHA256SUMS.txt","".join(f"{d}  {a}\n" for a,d in expected.items()))
    with ZipFile(path) as z:
        assert z.testzip() is None
        for a,h in expected.items():
            assert sha256(z.read(a)).hexdigest()==h
    print(path.name,len(files),path.stat().st_size,digest(path))

def main():
    geometry = {p.relative_to(OUT).as_posix():p for p in OUT.rglob("*") if p.is_file()
                and p.suffix not in (".zip",".html")}
    pack("MAG003_print.zip",geometry)
    required = [BASE/"tools"/n for n in ("print_geometry.py","check_print_slices.py")]
    required += [OLD/n for n in ("config.json","requirements.txt","mpm.py","evaluate.py","design.py")]
    for n in ("405e","a575","337c"):
        required.append(next((OLD/"results"/"review").glob(n+"*-low-primary.json")))
    required.append(OLD/"results"/"visc_finer.json")
    files = [p for p in ROOT.rglob("*") if p.is_file() and
             not {"tmp","__pycache__",".venv","rerun"}.intersection(p.relative_to(ROOT).parts)
             and p.suffix not in (".zip",".log",".pyc") and
             (p.parent==ROOT or p.relative_to(ROOT).parts[0] in {"output","figures","data"})]
    bundle = {p.relative_to(BASE).as_posix():p for p in files+required}
    pack("MAG003_research.zip",bundle)

if __name__=="__main__":
    main()
