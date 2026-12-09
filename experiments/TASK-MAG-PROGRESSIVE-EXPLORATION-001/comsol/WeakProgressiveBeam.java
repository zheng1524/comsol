import com.comsol.model.*;
import com.comsol.model.util.*;
public class WeakProgressiveBeam {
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
        m.component("c").geom("g").feature("iv").set("p",new double[]{0,0.005,0.01,0.015,0.01970334832805429,0.02,0.025,0.02670334832805429,0.03,0.03133062468144797,0.035,0.03633062468144797,0.04});
        m.component("c").geom("g").run();
        m.component("c").variable().create("section");
        m.component("c").variable("section").set("Asec","2.4e-05[m^2]");
        m.component("c").variable("section").set("EIsec","(if(x<0.01[m],6.148340459523333e-06,if(x<0.01970334832805429[m],8.96227610979488e-06,if(x<0.02[m],2.558415110979488e-05,if(x<0.02670334832805429[m],3.00638991816471e-05,if(x<0.03[m],1.34420241816471e-05,if(x<0.03133062468144797[m],6.853965266842065e-06,if(x<0.03633062468144797[m],2.677896526684206e-05,6.853965266842065e-06))))))))*1[N*m^2]");
        m.component("c").variable("section").set("EAsec","(if(x<0.01[m],12.12045722497058,if(x<0.01970334832805429[m],23.82379942272354,if(x<0.02[m],112.4737994227235,if(x<0.02670334832805429[m],118.4290800175088,if(x<0.03[m],29.77908001750883,if(x<0.03133062468144797[m],18.05266333479706,if(x<0.03633062468144797[m],257.1526633347971,18.05266333479706))))))))*1[N]");
        m.component("c").variable("section").set("masslin","(if(x<0.01[m],0.02750197687059499,if(x<0.01970334832805429[m],0.03272103487770104,if(x<0.02[m],0.03969603487770104,if(x<0.02670334832805429[m],0.0423517681159161,if(x<0.03[m],0.0353767681159161,if(x<0.03133062468144797[m],0.03014742013578788,if(x<0.03633062468144797[m],0.03284742013578788,0.03014742013578788))))))))*1[kg/m]");
        m.component("c").variable("section").set("Amag","(if(x<0.01[m],1.215258709451507e-06,if(x<0.02[m],4.378324168303659e-06,if(x<0.03[m],5.987859464191575e-06,2.818557658053258e-06))))*1[m^2]");
        m.component("c").variable("section").set("Wtail","if(x<0.005[m],(0.01159823660449732[N]+0.2697943931005368[N/m]*(0.005[m]-x)),if(x<0.01[m],(0.01024926463899463[N]+0.2697943931005368[N/m]*(0.01[m]-x)),if(x<0.015[m],(0.008644297878243397[N]+0.3209933521502472[N/m]*(0.015[m]-x)),if(x<0.01970334832805429[m],(0.007134554332090988[N]+0.3209933521502472[N/m]*(0.01970334832805429[m]-x)),if(x<0.02[m],(0.007019032801002193[N]+0.3894181021502472[N/m]*(0.02[m]-x)),if(x<0.025[m],(0.004941678574916508[N]+0.415470845217137[N/m]*(0.025[m]-x)),if(x<0.02670334832805429[m],(0.004233987005360595[N]+0.415470845217137[N/m]*(0.02670334832805429[m]-x)),if(x<0.03[m],(0.003089896915320791[N]+0.347046095217137[N/m]*(0.03[m]-x)),if(x<0.03133062468144797[m],(0.002696369733423968[N]+0.2957461915320791[N/m]*(0.03133062468144797[m]-x)),if(x<0.035[m],(0.001513975213597907[N]+0.3222331915320791[N/m]*(0.035[m]-x)),if(x<0.03633062468144797[m],(0.001085203775763572[N]+0.3222331915320791[N/m]*(0.03633062468144797[m]-x)),if(x<0.04[m],(0[N]+0.2957461915320791[N/m]*(0.04[m]-x)),0[N]))))))))))))");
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
