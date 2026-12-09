"""Isolate Beam interface assembly from its finite-rotation solver at 0.1% loads."""
import json
from weak import c, ROOT
from beam import evaluate

p=ROOT/"comsol"
source=(p/"UniformBeam.java").read_text()
for before,after in [
    ("public class UniformBeam","public class SmallLoadBeam"),
    ('"geometricNonlinearity","on"','"geometricNonlinearity","off"'),
    ("*min(1,1+ramp)","*0.001"),
    ("*max(0,ramp)*cos(thZ)","*ramp*0.001"),
    ("range(-1,0.05,1)","0 1")]:
    assert before in source
    source=source.replace(before,after)
(p/"SmallLoadBeam.java").write_text(source,encoding="ascii")
record=evaluate([0,0],dict(c,g=c["g"]*.001,B=c["B"]*.001))
(p/"SmallLoadBeam.input.json").write_text(json.dumps(dict(load_fraction=.001,
    reference={k:record[k] for k in ("J","tip_off","tip_on")}),indent=2))
