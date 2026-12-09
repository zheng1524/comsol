import com.comsol.model.*;
import com.comsol.model.physics.*;
import com.comsol.model.util.*;

public class DirectBeam {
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
        double[] xpos=new double[]{0,0.005,0.01,0.015,0.01894526967419446,0.02,0.025,0.02594526967419446,0.03,0.0334532449122555,0.035,0.0384532449122555,0.04};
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
        m.component("c").variable("section").set("EIsec","(if(X<0.005[m],6.146387700824847e-06,if(X<0.01[m],6.155928177964528e-06,if(X<0.015[m],8.157593438782337e-06,if(X<0.01894526967419446[m],1.01804590973037e-05,if(X<0.02[m],2.68023340973037e-05,if(X<0.025[m],3.01051853959764e-05,if(X<0.02594526967419446[m],3.005774531740382e-05,if(X<0.03[m],1.343587031740382e-05,if(X<0.0334532449122555[m],8.069670038023239e-06,if(X<0.035[m],2.799467003802324e-05,if(X<0.0384532449122555[m],2.616053864909017e-05,6.235538649090172e-06))))))))))))*1[N*m^2]");
        m.component("c").variable("section").set("EAsec","(if(X<0.005[m],12.07234349864484,if(X<0.01[m],12.2982905770018,if(X<0.015[m],22.14459010708689,if(X<0.01894526967419446[m],25.8480293580506,if(X<0.02[m],114.4980293580506,if(X<0.025[m],118.470456497069,if(X<0.02594526967419446[m],118.4228994497156,if(X<0.03[m],29.77289944971559,if(X<0.0334532449122555[m],21.93609655734211,if(X<0.035[m],261.0360965573421,if(X<0.0384532449122555[m],252.7592939550892,13.6592939550892))))))))))))*1[N]");
        m.component("c").variable("section").set("masslin","(if(X<0.005[m],0.02748052074939567,if(X<0.01[m],0.02758128093298729,if(X<0.015[m],0.03197219829099821,if(X<0.01894526967419446[m],0.03362373201102256,if(X<0.02[m],0.04059873201102256,if(X<0.025[m],0.04237021978923346,if(X<0.02594526967419446[m],0.04234901191676507,if(X<0.03[m],0.03537401191676506,if(X<0.0334532449122555[m],0.03187922143773365,if(X<0.035[m],0.03457922143773365,if(X<0.0384532449122555[m],0.0308882148718641,0.0281882148718641))))))))))))*1[kg/m]");
        m.component("c").variable("section").set("Amag","(if(X<0.005[m],1.20225499963374e-06,if(X<0.01[m],1.263321777568055e-06,if(X<0.015[m],3.924483812726187e-06,if(X<0.02[m],4.925413340013674e-06,if(X<0.025[m],5.999042296505127e-06,if(X<0.03[m],5.986189040463674e-06,if(X<0.035[m],3.868134204687056e-06,1.631160528402486e-06))))))))*1[m^2]");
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
