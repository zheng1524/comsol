import com.comsol.model.*;
import com.comsol.model.util.*;
public class WeakDirectBeam {
    static long previous=System.nanoTime();
    static void mark(String name) {
        long t=System.nanoTime();
        System.out.println("PHASE "+name+" "+(t-previous)*1e-9);
        previous=t;
    }
    public static Model run() {
        Model m=ModelUtil.create("Elastica");
        m.param().set("ramp","0");
        m.param().set("Bref","0.04[T]");
        m.param().set("Mr","90000[A/m]");
        m.param().set("Kref","1e-5[N*m^2]");
        m.component().create("c",true);
        m.component("c").geom().create("g",1);
        m.component("c").geom("g").create("iv","Interval");
        m.component("c").geom("g").feature("iv").set("p",new double[]{0,0.005,0.01,0.015,0.01894526967419446,0.02,0.025,0.02594526967419446,0.03,0.0334532449122555,0.035,0.0384532449122555,0.04});
        m.component("c").geom("g").run();
        m.component("c").variable().create("section");
        m.component("c").variable("section").set("Asec","2.4e-05[m^2]");
        m.component("c").variable("section").set("EIsec","(if(x<0.005[m],6.146387700824847e-06,if(x<0.01[m],6.155928177964528e-06,if(x<0.015[m],8.157593438782337e-06,if(x<0.01894526967419446[m],1.01804590973037e-05,if(x<0.02[m],2.68023340973037e-05,if(x<0.025[m],3.01051853959764e-05,if(x<0.02594526967419446[m],3.005774531740382e-05,if(x<0.03[m],1.343587031740382e-05,if(x<0.0334532449122555[m],8.069670038023239e-06,if(x<0.035[m],2.799467003802324e-05,if(x<0.0384532449122555[m],2.616053864909017e-05,6.235538649090172e-06))))))))))))*1[N*m^2]");
        m.component("c").variable("section").set("EAsec","(if(x<0.005[m],12.07234349864484,if(x<0.01[m],12.2982905770018,if(x<0.015[m],22.14459010708689,if(x<0.01894526967419446[m],25.8480293580506,if(x<0.02[m],114.4980293580506,if(x<0.025[m],118.470456497069,if(x<0.02594526967419446[m],118.4228994497156,if(x<0.03[m],29.77289944971559,if(x<0.0334532449122555[m],21.93609655734211,if(x<0.035[m],261.0360965573421,if(x<0.0384532449122555[m],252.7592939550892,13.6592939550892))))))))))))*1[N]");
        m.component("c").variable("section").set("masslin","(if(x<0.005[m],0.02748052074939567,if(x<0.01[m],0.02758128093298729,if(x<0.015[m],0.03197219829099821,if(x<0.01894526967419446[m],0.03362373201102256,if(x<0.02[m],0.04059873201102256,if(x<0.025[m],0.04237021978923346,if(x<0.02594526967419446[m],0.04234901191676507,if(x<0.03[m],0.03537401191676506,if(x<0.0334532449122555[m],0.03187922143773365,if(x<0.035[m],0.03457922143773365,if(x<0.0384532449122555[m],0.0308882148718641,0.0281882148718641))))))))))))*1[kg/m]");
        m.component("c").variable("section").set("Amag","(if(x<0.005[m],1.20225499963374e-06,if(x<0.01[m],1.263321777568055e-06,if(x<0.015[m],3.924483812726187e-06,if(x<0.02[m],4.925413340013674e-06,if(x<0.025[m],5.999042296505127e-06,if(x<0.03[m],5.986189040463674e-06,if(x<0.035[m],3.868134204687056e-06,1.631160528402486e-06))))))))*1[m^2]");
        m.component("c").variable("section").set("Wtail","if(x<0.005[m],(0.01159928902724214[N]+0.2695839085515715[N/m]*(0.005[m]-x)),if(x<0.01[m],(0.01024642719747912[N]+0.2705723659526053[N/m]*(0.01[m]-x)),if(x<0.015[m],(0.008678190871305655[N]+0.3136472652346925[N/m]*(0.015[m]-x)),if(x<0.01894526967419446[m],(0.007376848360087268[N]+0.3298488110281314[N/m]*(0.01894526967419446[m]-x)),if(x<0.02[m],(0.006956777157304335[N]+0.3982735610281314[N/m]*(0.02[m]-x)),if(x<0.025[m],(0.004878517876642434[N]+0.4156518561323803[N/m]*(0.025[m]-x)),if(x<0.02594526967419446[m],(0.004485811444644689[N]+0.4154438069034653[N/m]*(0.02594526967419446[m]-x)),if(x<0.03[m],(0.003078742750985771[N]+0.3470190569034653[N/m]*(0.03[m]-x)),if(x<0.0334532449122555[m],(0.001998791642875507[N]+0.3127351623041671[N/m]*(0.0334532449122555[m]-x)),if(x<0.035[m],(0.001474098037455845[N]+0.3392221623041671[N/m]*(0.035[m]-x)),if(x<0.0384532449122555[m],(0.0004277185973690854[N]+0.3030133878929868[N/m]*(0.0384532449122555[m]-x)),if(x<0.04[m],(0[N]+0.2765263878929868[N/m]*(0.04[m]-x)),0[N]))))))))))))");
        m.component("c").variable("section").set("Lbeam","0.04[m]");
        m.component("c").physics().create("ang","CoefficientFormPDE","g");
        m.component("c").physics("ang").feature("cfeq1").set("c","EIsec/Kref");
        m.component("c").physics("ang").feature("cfeq1").set("a","0");
        m.component("c").physics("ang").feature("cfeq1").set("f","(Mr*Amag*Bref*ramp-Wtail)*cos(u)/Kref");
        m.component("c").physics("ang").create("root","DirichletBoundary",0);
        m.component("c").physics("ang").feature("root").selection().set(1);
        m.component("c").physics("ang").feature("root").set("r","0");
        m.component("c").mesh().create("me");
        m.component("c").mesh("me").create("size1","Size");
        m.component("c").mesh("me").feature("size1").set("custom","on");
        m.component("c").mesh("me").feature("size1").set("hmaxactive","on");
        m.component("c").mesh("me").feature("size1").set("hmax",0.0002);
        m.component("c").mesh("me").create("edge","Edge");
        m.component("c").mesh("me").feature("edge").selection().geom("g",1);
        m.component("c").mesh("me").feature("edge").selection().all();
        mark("create_s");
        m.component("c").mesh("me").run();
        mark("mesh_s");
        m.study().create("std");
        m.study("std").create("stat","Stationary");
        m.study("std").feature("stat").set("useparam","on");
        m.study("std").feature("stat").set("pname",new String[]{"ramp"});
        m.study("std").feature("stat").set("plistarr",new String[]{"0 0.25 0.5 0.75 1"});
        m.study("std").feature("stat").set("punit",new String[]{""});
        m.study("std").run();
        mark("solve_s");
        m.result().numerical().create("int","IntLine");
        m.result().numerical("int").selection().all();
        m.result().numerical("int").set("expr", new String[]{"ramp/Lbeam","cos(u)-1","sin(u)"});
        double[][] values=m.result().numerical("int").getReal();
        for(int j=0;j<values[0].length;j++)
            System.out.println("BEAM_TIP "+(Math.rint(values[0][j]*100)/100)+" "+values[1][j]+" "+values[2][j]);
        mark("extract_s");
        return m;
    }
    public static void main(String[] args) {run();}
}
