"""Reproduce the historical transfer test and 19-control diagnostics from the initial notebook."""
from diagnose import jobs,DATA,ROOT,VIEWS,np,json

def main():
    cases = []
    for prefix in ["405e","a575","337c"]:
        p = next(ROOT.parent.glob("*002/results/review/"+prefix+"*-low-primary.json"))
        a = np.array(json.loads(p.read_text())["labels"])
        for div in [1,2]:
            for e in VIEWS:
                cases.append((prefix,a,e,"history",dict(div=div)))
    jobs(cases,"history_check.jsonl")
    a = np.array(json.loads((DATA/"panel.jsonl").read_text().splitlines()[19])["labels"])
    items = [(19,a,e,"mesh3",dict(div=3)) for e in VIEWS]
    for name,kw in [("off",dict(amp=0.)),("free",dict(mu=0.)),("heavy",dict(heavy=1.5)),
            ("stiff",dict(stiff=2.,scale=.6)),("repeat",{}),("R",dict(rotate=True))]:
        items.append((19,a,"ref",name,kw))
    jobs(items,"anchor.jsonl")

if __name__=="__main__":
    main()
