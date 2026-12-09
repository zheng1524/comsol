import com.comsol.model.*;
import com.comsol.model.physics.*;
import com.comsol.model.util.*;

public class UniformBeam {
    static long clock=System.nanoTime();
    static void mark(String phase) {
        long now=System.nanoTime();
        System.out.println("PHASE "+phase+" "+(now-clock)*1e-9);
        clock=now;
    }
    public static Model run() {
        Model m=ModelUtil.create("BeamModel");
        m.param().set("ramp","0");
        m.param().set("Bstar","0.04[T]");
        m.param().set("Mr","90000[A/m]");
        m.component().create("c",true);
        m.component("c").geom().create("g",2);
        double[] xpos=new double[]{0,0.005,0.01,0.015,0.01970394736842105,0.02,0.025,0.02670394736842105,0.03,0.03132894736842105,0.035,0.03632894736842106,0.04};
        m.component("c").geom("g").create("outline","Polygon");
        m.component("c").geom("g").feature("outline").set("type","open");
        m.component("c").geom("g").feature("outline").set("x",xpos);
        m.component("c").geom("g").feature("outline").set("y",new double[xpos.length]);
        m.component("c").geom("g").run();
        double[][] points=m.component("c").geom("g").getVertexCoord();
        int root=0,tip=0;
        for(int j=0;j<points[0].length;j++) {
            if(Math.abs(points[0][j])<1e-10) root=j+1;
            if(Math.abs(points[0][j]-xpos[xpos.length-1])<1e-10) tip=j+1;
        }
        if(root==0 || tip==0) throw new IllegalArgumentException("Missing beam endpoint");
        m.component("c").variable().create("section");
        m.component("c").variable("section").set("Asec","2.4e-05[m^2]");
        m.component("c").variable("section").set("EIsec","(if(X<0.01970394736842105[m],7.685253333333334e-06,if(X<0.02670394736842105[m],2.430712833333333e-05,if(X<0.03132894736842105[m],7.685253333333334e-06,if(X<0.03632894736842106[m],2.761025333333333e-05,7.685253333333334e-06)))))*1[N*m^2]");
        m.component("c").variable("section").set("EAsec","(if(X<0.01970394736842105[m],20.944,if(X<0.02670394736842105[m],109.594,if(X<0.03132894736842105[m],20.944,if(X<0.03632894736842106[m],260.044,20.944)))))*1[N]");
        m.component("c").variable("section").set("masslin","(if(X<0.01970394736842105[m],0.0314368,if(X<0.02670394736842105[m],0.0384118,if(X<0.03132894736842105[m],0.0314368,if(X<0.03632894736842106[m],0.0341368,0.0314368)))))*1[kg/m]");
        m.component("c").variable("section").set("Amag","(3.6e-06)*1[m^2]");
        m.component("c").physics().create("b","HermitianBeam","g");
        Physics b=m.component("c").physics("b");
        b.selection().all();
        b.feature("emm1").set("E_mat","userdef");
        b.feature("emm1").set("E","EAsec/Asec");
        b.feature("emm1").set("nu_mat","userdef");
        b.feature("emm1").set("nu","0.3");
        b.feature("emm1").set("rho_mat","userdef");
        b.feature("emm1").set("rho","masslin/Asec");
        b.feature("csd1").set("CrossSectionDefinition","UserDefined");
        b.feature("csd1").set("area","Asec");
        b.feature("csd1").set("Izz","EIsec*Asec/EAsec");
        b.create("fix","Fixed",0);
        b.feature("fix").selection().set(root);
        b.create("load","EdgeLoad",1);
        b.feature("load").selection().all();
        b.feature("load").set("LoadTypeForce","ForceLength");
        b.feature("load").set("FeperLength",new String[]{"0","-masslin*9.81[m/s^2]*min(1,1+ramp)","0"});
        b.feature("load").set("MeperLengthB","Mr*Amag*Bstar*max(0,ramp)*cos(thZ)");
        m.component("c").mesh().create("mesh");
        m.component("c").mesh("mesh").create("size1","Size");
        m.component("c").mesh("mesh").feature("size1").set("custom","on");
        m.component("c").mesh("mesh").feature("size1").set("hmaxactive","on");
        m.component("c").mesh("mesh").feature("size1").set("hmax",0.00020);
        m.component("c").mesh("mesh").create("edges","Edge");
        m.component("c").mesh("mesh").feature("edges").selection().geom("g",1);
        m.component("c").mesh("mesh").feature("edges").selection().all();
        mark("create_s");
        m.component("c").mesh("mesh").run();
        mark("mesh_s");
        m.study().create("std");
        m.study("std").create("stat","Stationary");
        m.study("std").feature("stat").set("geometricNonlinearity","on");
        m.study("std").feature("stat").set("useparam","on");
        m.study("std").feature("stat").set("pname",new String[]{"ramp"});
        m.study("std").feature("stat").set("plistarr",new String[]{"range(-1,0.05,1)"});
        m.study("std").feature("stat").set("punit",new String[]{""});
        m.study("std").run();
        mark("solve_s");
        m.result().numerical().create("tip","EvalPoint");
        m.result().numerical("tip").selection().set(tip);
        m.result().numerical("tip").set("expr",new String[]{"ramp","u","v"});
        double[][] vals=m.result().numerical("tip").getReal();
        for(int j=0;j<vals[0].length;j++)
            System.out.println("BEAM_TIP "+vals[0][j]+" "+vals[1][j]+" "+vals[2][j]);
        mark("extract_s");
        return m;
    }
    public static void main(String[] args) {run();}
}
