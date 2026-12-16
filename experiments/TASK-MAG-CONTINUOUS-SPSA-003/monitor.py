"""Summarize progress without opening a model or changing experiment files."""
from pathlib import Path
import json,re,time
from collections import Counter
from pilot import HERE

def summary():
    print(time.strftime("%H:%M:%S"))
    files=sorted((HERE/"local").glob("*/input.json"))
    tally=Counter()
    jobs=[]
    for f in files:
        p=f.parent
        if not re.match("^[AFDNB][0-9_]",p.name):
            continue
        if (p/"records.json").exists():
            for r in json.loads((p/"records.json").read_text()):
                tally[r["status"]]+=1
        elif (p/"batch.log").exists():
            with (p/"batch.log").open("rb") as log:
                log.seek(max(0,(p/"batch.log").stat().st_size-10000))
                tail=log.read()
            steps=re.findall(rb"(?m)^ *[0-9]+ +([0-9.]+) +[0-9.e-]+ ",tail)
            jobs.append(p.name+"="+(steps[-1].decode() if steps else "IO"))
        else:
            jobs.append(p.name+"=compile")
    h=HERE/"results"/"history.json"
    if h.exists():
        history=json.loads(h.read_text())
        print("pairs",[(g,len(v["updates"]),sum(u["reason"]=="invalid_pair" for u in v["updates"])) for g,v in history.items()])
    print(sum(tally.values()),dict(tally),*jobs)

if __name__=="__main__":summary()
