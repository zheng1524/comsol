"""Generate an isolated 003.1 transient-adjoint diagnostic. Does not run COMSOL.

From this directory:
    python -B bdf_probe.py bdf1
    cd local/bdf1
    comsolcompile.exe BdfProbe.java
    comsolbatch.exe -np 1 -inputfile BdfProbe.class -nosave

Independent of the frozen generalized-alpha evaluation and the training ledger.
Only the t0 coefficient is varied. The COMSOL 6.1 sensitivity objective uses the
last time, see comsol_ref_solver.35.047 and comsol_ref_solver.35.191.
"""
import argparse
import hashlib
import json
import re
from solve import HERE, ZERO, NOM, case, generate

# Use the original geometry, force law, state equations and domain mapping.
# The four FD models are only created after successful retrieval of fsens.
BASE = case("bdf", z=ZERO, xi=NOM, cycles=-1)  # 4T - 1T, ending at 0.36 s
HEAD = r"""
    // In this weak form u is numerically expressed in metres. Constant thickness
    // cancels in the ratio. rhoA includes both modules exactly once.
    String J = "1e6*c.intop1(c.rhoA*c.u)/c.intop1(c.rhoA)";
    m.component("c").cpl().create("intop1","Integration","g");
    m.component("c").cpl("intop1").selection().geom("g",2);
    m.component("c").cpl("intop1").selection().all();
    m.study().create("st");
    m.study("st").setGenPlots(false);
    m.study("st").create("time","Transient");
    String times = "0 " + p[14];
    m.study("st").feature("time").set("tlist",times);
    if (adjoint) {
      m.study("st").create("sens","Sensitivity");
      StudyFeature s = m.study("st").feature("sens");
      s.set("gradientMethod","adjoint");
      s.set("gradientStep","time");
      s.setIndex("optobj",J,0);
      s.setIndex("descr","Final horizontal COM displacement in um",0);
      s.setIndex("pname","zTheta",0);
      s.setIndex("initval",Double.toString(z),0);
      s.setIndex("scale",1,0);
      s.setIndex("valuetype","real",0);
    }
    // Generate the whole time + sensitivity sequence, including COMSOL's
    // control-variable bookkeeping. Adjust BDF on this generated solver.
    m.study("st").createAutoSequences("all");
    String[] ids=m.sol().tags();
    if(ids.length!=1) throw new IllegalStateException("solver tags "+Arrays.toString(ids));
    SolverSequence sol=m.sol(ids[0]);
    SolverFeature f=null, sn=null;
    for(String id:sol.feature().tags()){
      SolverFeature node=sol.feature(id);
      out("FEATURE "+id+" "+node.getType());
      if("Time".equals(node.getType())) f=node;
    }
    if(f==null) throw new IllegalStateException("time solver missing");
    f.set("tlist",times);
    f.set("timemethod","bdf"); f.set("tstepsbdf","manual");
    f.set("bdforder","2"); f.set("timestepbdf",p[15]); f.set("consistent","off");
    f.set("rtol",1e-6); f.set("atolglobalmethod","unscaled");
    f.set("atolglobalvaluemethod","manual"); f.set("atolglobal","1e-9");
    for(String id:f.feature().tags()){
      SolverFeature node=f.feature(id);
      out("TIME_FEATURE "+id+" "+node.getType());
      if("Sensitivity".equals(node.getType())) sn=node;
      if("FullyCoupled".equals(node.getType())){
        node.set("dtech","auto"); node.set("initstep",1.0); node.set("maxiter",16);
      }
    }
    if(adjoint){
      if(sn==null) throw new IllegalStateException("sensitivity solver missing");
      String method=sn.getString("sensmethod");
      out("SENS_METHOD "+method);
      if(!"adjoint".equals(method)) throw new IllegalStateException("not adjoint");
    }
    out("START z="+z+" adjoint="+adjoint+" dt="+p[15]+" end="+p[14]+" build_s="+sec(begin));
    long start=tick();
    sol.runAll();
    out("SOLVED z="+z+" solve_s="+sec(start));
    if(!"bdf".equals(f.getString("timemethod")))
      throw new IllegalStateException("unexpected time method");

    m.result().numerical().create("ev","EvalGlobal");
    NumericalFeature ev=m.result().numerical("ev");
    ev.set("expr",new String[]{"t/1[s]",J,"3000*c.intop1(c.rhoA)/1[m^2]"});
    double[][] a=ev.getReal();
    int last=a[0].length-1;
    if(last<1 || Math.abs(a[0][0])>1e-10 || Math.abs(a[0][last]-.36)>1e-10)
      throw new IllegalStateException("incomplete time interval");
    value=a[1][last];
    out("STATE z="+z+" t="+a[0][last]+" J0_um="+a[1][0]
       +" J_um="+value+" mass_mg="+a[2][last]);
    if(!Double.isFinite(value) || !(Math.abs(a[1][0])<1e-7)
       || !(Math.abs(a[2][last]/384.6-1)<.005))
      throw new IllegalStateException("invalid state or mass");
    if(adjoint){
      int nf=sol.getNU("Fsens"), fw=sol.getNU("Sens");
      out("SOLVER method="+sn.getString("sensmethod")+" Adj="+sol.getNU("Adj")
         +" Fsens="+nf+" Sens="+fw);
      if(!"adjoint".equals(sn.getString("sensmethod")) || nf<1 || fw!=0)
        throw new IllegalStateException("functional adjoint unavailable");
      m.result().numerical().create("grad","EvalGlobal");
      NumericalFeature grad=m.result().numerical("grad");
      grad.set("expr",new String[]{"fsens(zTheta)"});
      grad.set("innerinput","last");
      gradient=grad.getReal()[0][0];
      out("GRAD fsens_um="+gradient);
      if(!Double.isFinite(gradient)) throw new IllegalStateException("nonfinite gradient");
    }
    out("DONE z="+z+" total_s="+sec(begin));
  }
  static double z, value, gradient;
  static boolean adjoint;
  static double trial(double coord,boolean sens) {
    z=coord;
    adjoint=sens;
    out("TRIAL z="+z+" adjoint="+adjoint);
    job0();
    ModelUtil.remove("Robot");
    m=null;
    return value;
  }
  public static void main(String[] args) {
    try {
      out("VERSION "+ModelUtil.getComsolVersion());
      trial(0,true);
      double[] steps={.02,.005}, fd=new double[2];
      boolean pass=true;
      for(int i=0;i<steps.length;i++){
        double h=steps[i];
        double plus=trial(h,false), minus=trial(-h,false);
        fd[i]=(plus-minus)/(2*h);
        double gap=Math.abs(fd[i]-gradient);
        double rel=gap/Math.max(Math.abs(fd[i]),1e-12);
        out("DIFF h="+h+" plus_um="+plus+" minus_um="+minus+" fd_um="+fd[i]
           +" abs_um="+gap+" relative="+rel);
        pass &= gradient*fd[i]>0 && rel<.05;
      }
      double drift=Math.abs(fd[0]-fd[1])/Math.max(Math.abs(fd[1]),1e-12);
      out("END fd_relative_change="+drift+" pass="+(pass && drift<.05));
    } catch(RuntimeException e) {
      out("FAIL z="+z+" adjoint="+adjoint+" "+e.toString());
      throw e;
    }
  }
"""


def source(first_order=False):
    java = generate([BASE])
    front, sep, tail = java.partition('    m.study().create("st");')
    if not sep or tail.count("static void job0()") != 1:
        raise RuntimeError("check template study and geometry entry points")
    if BASE["period"] != .12 or BASE["fpc"]*BASE["sub"] != 120 or any(BASE["z"]):
        raise RuntimeError("unexpected baseline")
    # Insert t0 directly into thetaA to expose its parameter derivative to
    # COMSOL. The generated baseline phiOff value is exactly zero.
    for before, after in (
        ("public class Crawl {", "public class BdfProbe {"),
        ('"S3 "+line', '"BDF "+line'),
        ('    v("thetaA",', '    m.param().set("zTheta",Double.toString(z));\n    v("thetaA",'),
        ("+phiOff+phiOne", "+pi/12*zTheta+phiOne"),
    ):
        if front.count(before) != 1:
            raise RuntimeError(f"unexpected template at {before}")
        front = front.replace(before, after)
    if first_order:
        # Independent velocity fields remove second derivatives in time.
        # Q1 spaces agree, so the weak kinematic constraints use a nonsingular
        # reference mass matrix. Unknowns spU,spV are numerical SI velocities.
        front=front.replace('component(new String[]{"u","v"})','component(new String[]{"u","v","spU","spV"})')
        for var,vel in [("u","spU"),("v","spV")]:
            front=front.replace(var+'tt*1[s^2]',vel+'t*1[s]')
            front=front.replace(var+'t*1[s]',vel)
            for coord in ("x","y"):
                front=front.replace('d('+var+coord+',t)','('+vel+coord+'/1[s])')
        front=front.replace('p22*test(vy)*1[m])"});',
            'p22*test(vy)*1[m])","3*(ut*1[s]-spU)*test(spU)","3*(vt*1[s]-spV)*test(spV)"});')
        if 'test(spV)' not in front or 'spUt*1[s]' not in front:
            raise RuntimeError("kinematics insertion failed")
    return front + HEAD + "  " + tail[tail.index("static void job0()"):]


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("label", help="new directory name under local/")
    label = parser.parse_args().label
    if not re.fullmatch(r"[a-zA-Z0-9_-]+", label):
        parser.error("use letters, digits, '_' or '-'")
    java = source(first_order=label.startswith("split")).encode("ascii")
    root = HERE / "local" / label
    root.mkdir(parents=True, exist_ok=False)
    (root/"BdfProbe.java").write_bytes(java)
    cfg = dict(baseline=BASE, diagnostic_only=True, first_order=label.startswith("split"),forward="manual BDF2",
               adjoint_backward="COMSOL automatic", end_s=.36, dt_s=.001,
               coordinate="t0", radii=[.02, .005], relative_check=.05,
               objective="horizontal displacement of total COM in um at 0.36 s",
               java_sha256=hashlib.sha256(java).hexdigest(),
               template_sha256=hashlib.sha256((HERE/"Crawl.java.in").read_bytes()).hexdigest())
    (root/"diagnostic.json").write_text(json.dumps(cfg, indent=2), encoding="utf8")
    print(root/"BdfProbe.java")
