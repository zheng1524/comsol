import com.comsol.model.*;
import com.comsol.model.util.*;
public class WeakUniformBeam {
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
        m.component("c").geom("g").feature("iv").set("p",new double[]{0,0.005,0.01,0.015,0.01970394736842105,0.02,0.025,0.02670394736842105,0.03,0.03132894736842105,0.035,0.03632894736842106,0.04});
        m.component("c").geom("g").run();
        m.component("c").variable().create("section");
        m.component("c").variable("section").set("Asec","2.4e-05[m^2]");
        m.component("c").variable("section").set("EIsec","(if(x<0.01970394736842105[m],7.685253333333334e-06,if(x<0.02670394736842105[m],2.430712833333333e-05,if(x<0.03132894736842105[m],7.685253333333334e-06,if(x<0.03632894736842106[m],2.761025333333333e-05,7.685253333333334e-06)))))*1[N*m^2]");
        m.component("c").variable("section").set("EAsec","(if(x<0.01970394736842105[m],20.944,if(x<0.02670394736842105[m],109.594,if(x<0.03132894736842105[m],20.944,if(x<0.03632894736842106[m],260.044,20.944)))))*1[N]");
        m.component("c").variable("section").set("masslin","(if(x<0.01970394736842105[m],0.0314368,if(x<0.02670394736842105[m],0.0384118,if(x<0.03132894736842105[m],0.0314368,if(x<0.03632894736842106[m],0.0341368,0.0314368)))))*1[kg/m]");
        m.component("c").variable("section").set("Amag","(3.6e-06)*1[m^2]");
        m.component("c").variable("section").set("Wtail","if(x<0.005[m],(0.01140523353[N]+0.308395008[N/m]*(0.005[m]-x)),if(x<0.01[m],(0.009863258490000002[N]+0.308395008[N/m]*(0.01[m]-x)),if(x<0.015[m],(0.008321283450000001[N]+0.308395008[N/m]*(0.015[m]-x)),if(x<0.01970394736842105[m],(0.006870609563684212[N]+0.308395008[N/m]*(0.01970394736842105[m]-x)),if(x<0.02[m],(0.00675905108269737[N]+0.3768197580000001[N/m]*(0.02[m]-x)),if(x<0.025[m],(0.004874952292697369[N]+0.3768197580000001[N/m]*(0.025[m]-x)),if(x<0.02670394736842105[m],(0.004232871257684212[N]+0.3768197580000001[N/m]*(0.02670394736842105[m]-x)),if(x<0.03[m],(0.003216385080000001[N]+0.308395008[N/m]*(0.03[m]-x)),if(x<0.03132894736842105[m],(0.002806544345684211[N]+0.308395008[N/m]*(0.03132894736842105[m]-x)),if(x<0.035[m],(0.001577174868947368[N]+0.334882008[N/m]*(0.035[m]-x)),if(x<0.03632894736842106[m],(0.001132134305684209[N]+0.334882008[N/m]*(0.03632894736842106[m]-x)),if(x<0.04[m],(0[N]+0.308395008[N/m]*(0.04[m]-x)),0[N]))))))))))))");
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
