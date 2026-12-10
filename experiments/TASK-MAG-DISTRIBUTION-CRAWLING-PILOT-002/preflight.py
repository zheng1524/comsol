"""Run/resume named, immutable preflight cases. Each run is independently recorded."""
import argparse
import json
from pathlib import Path
import numpy as np
from design import SEED
from evaluate import evaluate

SECOND=[0.118,-0.114,-0.507,0.266,0.466,0.293,-0.105,-0.537,-0.408,0.067]
CASES={
    "reference":{}, "low":{"env":"low"},"no_field":{"drive":0},"no_friction":{"mu":0},
    "half_dt":{"dt_scale":0.5},"fine":{"refine":2},"long":{"cycles":8,"warm":4},
    "stiff":{"stiffness":2},"heavy":{"payload":1.5},"grid_shift":{"shift":0.5},
    "reverse":{"ellipse":-0.5},"vertical":{"ellipse":0},"strong":{"drive":1.5},
    "second":{"p":SECOND},"second_fine":{"p":SECOND,"refine":2},
    "inherit18":{"p":np.pad(SEED,(0,8))},"inherit34":{"p":np.pad(SEED,(0,24))}
}
for scale in (0.12,0.25,0.4):
    for orientation in (0.5,-0.5):
        label=f"drive{int(100*scale)}_{'pos' if orientation>0 else 'neg'}"
        CASES[label]={"drive":scale,"ellipse":orientation}
CASES.update(weak_free={"drive":0.25,"mu":0},weak_low={"drive":0.25,"env":"low"},
             weak_half={"drive":0.25,"dt_scale":0.5},weak_fine={"drive":0.25,"refine":2},
             weak_long={"drive":0.25,"cycles":8,"warm":4},weak_stiff={"drive":0.25,"stiffness":2},
             weak_heavy={"drive":0.25,"payload":1.5}, weak_second={"drive":0.25,"p":SECOND},
             weak_second_fine={"drive":0.25,"p":SECOND,"refine":2})
CASES.update(fine_dt={"drive":0.25,"refine":2,"dt_scale":0.5},
             fine_long={"drive":0.25,"refine":2,"cycles":8,"warm":4},
             finer={"drive":0.25,"refine":3},fine_low={"drive":0.25,"refine":2,"env":"low"},
             fine_shift={"drive":0.25,"refine":2,"shift":0.5},
             weak_inherit18={"drive":0.25,"p":np.pad(SEED,(0,8))},
             weak_inherit34={"drive":0.25,"p":np.pad(SEED,(0,24))})
for tag,options in {
    "visc":{}, "visc_dt":{"dt_scale":0.5}, "visc_long":{"warm":4,"cycles":8},
    "visc_finer":{"refine":3}, "visc_low":{"env":"low"},
    "slow":{"period":0.18}, "slow_dt":{"period":0.18,"dt_scale":0.5},
    "slow_finer":{"period":0.18,"refine":3},
}.items():
    CASES[tag]={"drive":0.25,"refine":2,"viscosity":0.8,**options}
for tag,options in {"third_dt":{"dt_scale":0.5},"third_long":{"cycles":8,"warm":4},
                    "quarter":{"refine":4},"third_low":{"env":"low"},
                    "third_second":{"p":SECOND},"quarter_second":{"refine":4,"p":SECOND},
                    "third_low_second":{"env":"low","p":SECOND}}.items():
    CASES[tag]={"drive":0.25,"viscosity":0.8,"refine":3,**options}
for tag,options in {
    "low_dt":{"dt_scale":0.5}, "low_quarter":{"refine":4}, "low_long":{"warm":4,"cycles":8},
    "low_seed3":{"p":[0.259,0.589,0.564,-0.011,0.458,0.595,-0.108,0.138,0.122,-0.025]},
    "low_seed4":{"p":[-0.238,-0.263,0.381,0.324,0.301,-0.49,0.607,0.167,-0.046,0.537]},
}.items():
    CASES[tag]={"drive":0.25,"viscosity":0.8,"refine":3,"env":"low",**options}
for tag,options in {"primary_no_field":{"drive":0.},"primary_free":{"mu":0.},
                    "primary_stiff":{"stiffness":2.},"primary_heavy":{"payload":1.5}}.items():
    CASES[tag]={"drive":0.25,"viscosity":0.8,"refine":3,**options}


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument("directory",type=Path)
    parser.add_argument("names",nargs="*",help="case names; omit to run the complete preflight")
    args=parser.parse_args()
    args.directory.mkdir(exist_ok=True,parents=True)
    for name in args.names or CASES:
        if name not in CASES:
            parser.error(f"unknown case {name}")
        path=args.directory/(name+".json")
        if path.exists():
            continue
        kw=dict(CASES[name])
        p=kw.pop("p",SEED)
        rec=evaluate(p,save=args.directory/(name+".npz"),**kw)
        rec.update(strategy="preflight",seed=None,case=name,retries=0,cache_hit=False)
        temp=path.with_suffix(".tmp")
        temp.write_text(json.dumps(rec,indent=1,allow_nan=False),encoding="utf8")
        temp.replace(path)
        print(name,rec["status"],rec.get("step_mm"),rec.get("max_neighbor_ratio"),round(rec["wall_s"],2),flush=True)


if __name__=="__main__":
    main()

