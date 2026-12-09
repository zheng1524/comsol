"""Last native large-rotation diagnostic: remove interior geometric vertices and use a coarser discretization."""
from pathlib import Path
import re
folder=Path(__file__).resolve().parent
s=(folder/"UniformBeam.java").read_text()
s=s.replace("public class UniformBeam","public class SingleEdgeBeam")
s,n=re.subn(r"double\[\] xpos=new double\[\]\{[^}]+\};","double[] xpos=new double[]{0,0.04};",s)
assert n==1
s=s.replace('set("hmax",0.00020)','set("hmax",0.001)')
(folder/"SingleEdgeBeam.java").write_text(s,encoding="ascii")
