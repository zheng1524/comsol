"""One real feedback step: use solved plate candidates to target 1.25x baseline travel."""
import argparse
import json
import math
from pathlib import Path


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument("root",type=Path,help="run folder with baseline, thin and thick")
    parser.add_argument("output",type=Path,help="new JSON design file for run.py")
    args=parser.parse_args()
    records=[json.loads((args.root/name/"record.json").read_text()) for name in ("baseline","thin","thick")]
    if any(r["status"]!="solved" for r in records):
        raise ValueError("all three inputs must be solved")
    points=[(r["metrics"]["max_w_mm"],r["case"]["plate_mm"]) for r in records]
    target=1.25*points[0][0]
    sorted_points=sorted(points)
    method="linear interpolation in measured displacement"
    for (low_w,low_h),(high_w,high_h) in zip(sorted_points,sorted_points[1:]):
        if low_w<=target<=high_w and high_w>low_w:
            h=low_h+(high_h-low_h)*(target-low_w)/(high_w-low_w)
            break
    else:
        # No bracket. Take at most one 0.10 mm trial in the direction suggested by
        # the nearest pair's response. The forward solve determines its actual score.
        nearest,neighbor=sorted(points,key=lambda p:abs(p[0]-target))[:2]
        delta_w=nearest[0]-neighbor[0]
        if delta_w==0:
            raise ValueError("no response slope for bounded exploratory step")
        delta_h=(target-nearest[0])*(nearest[1]-neighbor[1])/delta_w
        h=max(0.70,min(1.30,nearest[1]+math.copysign(min(0.10,abs(delta_h)),delta_h)))
        method="unbracketed target; bounded slope-directed trial"
    if any(abs(round(h,5)-prev_h)<1e-5 for _,prev_h in points):
        raise ValueError("proposal duplicates an evaluated thickness")
    candidate={"id":"feedback","gap_mm":records[0]["case"]["gap_mm"],"plate_mm":round(h,5),
               "target_w_mm":target,"proposal":method}
    with args.output.open("x",encoding="utf8") as f:
        json.dump([candidate],f,indent=2)
    print(json.dumps(candidate))


if __name__=="__main__":
    main()
