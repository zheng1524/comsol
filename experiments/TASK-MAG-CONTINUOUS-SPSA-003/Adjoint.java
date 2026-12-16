import com.comsol.model.*;
import com.comsol.model.util.ModelUtil;

/**
 * Isolated linear strip check, never used for crawling scores or optimization.
 * J = average vertical displacement of the free end divided by 1 micrometre.
 * zTheta is dimensionless, theta = 30 deg + 15 deg * zTheta.
 */
public class Adjoint {
    static final String J = "c.aveop1(c.v)/1[um]";

    static double solve(double z, boolean sensitivity) {
        long start = System.nanoTime();
        Model m = ModelUtil.create("Beam");
        m.param().set("zTheta", Double.toString(z));
        m.param().set("widthZ", "3[mm]");
        m.param().set("bY", "0.01[mT]"); // small enough for linear kinematics
        m.component().create("c", true);
        m.component("c").geom().create("g", 2);
        m.component("c").geom("g").create("r", "Rectangle");
        m.component("c").geom("g").feature("r").set("size", new double[]{.008, .001});
        m.component("c").geom("g").run();

        m.component("c").material().create("mat", "Common");
        m.component("c").material("mat").propertyGroup("def").set("youngsmodulus", "18[kPa]");
        m.component("c").material("mat").propertyGroup("def").set("poissonsratio", "0.30");
        m.component("c").material("mat").propertyGroup("def").set("density", "1550[kg/m^3]");
        m.component("c").physics().create("s", "SolidMechanics", "g");
        m.component("c").physics("s").prop("Type2D").set("Type2D", "PlaneStrain");
        m.component("c").physics("s").prop("d").set("d", "widthZ");
        m.component("c").physics("s").create("fix", "Fixed", 1);
        m.component("c").physics("s").feature("fix").selection().set(1);
        m.component("c").physics("s").create("mag", "WeakContribution", 2);
        m.component("c").physics("s").feature("mag").selection().all();
        // Magnetic virtual work +width * B_y * (M_X test(v_X) + M_Y test(v_Y)).
        m.component("c").physics("s").feature("mag").set("weakExpression",
            "widthZ*55000[A/m]*bY*(cos(pi/6+pi/12*zTheta)*test(vX)"
            + "+sin(pi/6+pi/12*zTheta)*test(vY))");

        m.component("c").cpl().create("aveop1", "Average", "g");
        m.component("c").cpl("aveop1").selection().geom("g", 1);
        m.component("c").cpl("aveop1").selection().set(4);
        m.component("c").mesh().create("mesh", "g");
        m.component("c").mesh("mesh").autoMeshSize(3);
        m.study().create("std");
        m.study("std").create("stat", "Stationary");
        if (sensitivity) {
            m.study("std").create("sens", "Sensitivity");
            m.study("std").feature("sens").set("gradientMethod", "adjoint");
            m.study("std").feature("sens").setIndex("optobj", J, 0);
            m.study("std").feature("sens").setIndex("descr", "End displacement in um", 0);
            m.study("std").feature("sens").setIndex("pname", "zTheta", 0);
            m.study("std").feature("sens").setIndex("initval", Double.toString(z), 0);
            m.study("std").feature("sens").setIndex("scale", 1, 0);
            m.study("std").feature("sens").setIndex("valuetype", "real", 0);
        }
        System.out.println("ADJ START z=" + z + " sensitivity=" + sensitivity);
        m.study("std").run();
        double elapsed = (System.nanoTime() - start)*1e-9;
        m.result().numerical().create("ev", "EvalGlobal");
        m.result().numerical("ev").set("expr", new String[]{J});
        double value = m.result().numerical("ev").getReal()[0][0];
        System.out.println("ADJ STATE z=" + z + " J_um=" + value + " build_solve_s=" + elapsed);
        if (!Double.isFinite(value)) throw new IllegalStateException("nonfinite value");
        if (!sensitivity) {
            ModelUtil.remove("Beam");
            return value;
        }

        // Inspect the solver that actually ran, not only the study setting.
        SolverSequence sol = m.sol("sol1");
        String method = sol.feature("s1").feature("sn1").getString("sensmethod");
        int nAdj = sol.getNU("Adj"), nFunc = sol.getNU("Fsens"), nFwd = sol.getNU("Sens");
        System.out.println("ADJ SOLVER method=" + method + " Adj=" + nAdj
                           + " Fsens=" + nFunc + " Sens=" + nFwd);
        // The native 6.1 log reports adjoint sensitivity. Only the scalar
        // functional gradient is retained, not the full dual displacement.
        if (!"adjoint".equals(method) || nFunc < 1 || nFwd != 0)
            throw new IllegalStateException("functional sensitivity unavailable");
        m.result().numerical().create("evGrad", "EvalGlobal");
        m.result().numerical("evGrad").set("expr", new String[]{"fsens(zTheta)"});
        double g = m.result().numerical("evGrad").getReal()[0][0];
        System.out.println("ADJ GRAD fsens_um=" + g);
        return g;
    }

    public static void main(String[] args) {
        double[] steps = {.02, .005}, fd = new double[steps.length];
        for (int i=0; i<steps.length; i++) {
            double h = steps[i];
            fd[i] = (solve(h, false) - solve(-h, false))/(2*h);
            System.out.println("ADJ DIFF h=" + h + " centered_um=" + fd[i]);
        }
        // Keep the solved sensitivity model for native batch saving.
        double g = solve(0., true);
        boolean pass = Double.isFinite(g) && g < 0;
        for (int i=0; i<steps.length; i++) {
            double gap = Math.abs(fd[i]-g), relative = gap/Math.max(Math.abs(fd[i]), 1e-12);
            System.out.println("ADJ CHECK h=" + steps[i] + " abs_um=" + gap + " relative=" + relative);
            pass &= fd[i]*g > 0 && relative < .001;
        }
        double drift = Math.abs(fd[0]-fd[1])/Math.max(Math.abs(fd[1]), 1e-12);
        System.out.println("ADJ END fd_relative_change=" + drift + " pass=" + (pass && drift < .001));
    }
}
