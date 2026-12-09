"""Export material top-face samples from the completed view_baseline run."""
import argparse
import csv
import math
from pathlib import Path
import re


def main():
    p=argparse.ArgumentParser()
    p.add_argument("run",type=Path)
    p.add_argument("csv",type=Path)
    a=p.parse_args()
    folder=a.run
    raw=(folder/"batch.log").read_bytes()
    marker=re.search(rb"(?m)^PLATE_VIEW (\d+)",raw)
    points=[list(map(float,l.split())) for l in re.findall(rb"(?m)^PLATE_POINT ([^\r\n]+)",raw)]
    if not marker or int(marker[1])!=len(points) or not list(folder.glob("solved*.mph")):
        raise RuntimeError("postprocessing failed; inspect batch.log")
    solid_points = []
    for row in points:
        if len(row) != 6 or not all(math.isfinite(row[i]) for i in (0,1,2,4)):
            raise ValueError("invalid coordinates or flux density")
        # The material top plane includes traces from neighboring air elements.
        # Both structural fields are undefined on that side of the interface.
        if math.isnan(row[3]) and math.isnan(row[5]):
            continue
        if not math.isfinite(row[3]) or not math.isfinite(row[5]):
            raise ValueError("incomplete structural trace")
        solid_points.append(row)
    if not solid_points:
        raise ValueError("missing solid-side traces")
    with a.csv.open("w",newline="",encoding="utf8") as f:
        w=csv.writer(f)
        w.writerow(["X_mm","Y_mm","Z_mm","w_mm","B_T","mises_MPa"])
        w.writerows(solid_points)
    print(f"{len(solid_points)} solid-side samples, {len(points)-len(solid_points)} air-side traces")


if __name__=="__main__":
    main()
