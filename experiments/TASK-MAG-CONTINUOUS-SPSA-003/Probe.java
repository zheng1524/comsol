import com.comsol.model.*;
import com.comsol.model.util.ModelUtil;
import java.util.Arrays;
public class Probe {
  public static void main(String[] args) throws Exception {
    System.out.println("CHECK version "+ModelUtil.getComsolVersion());
    for(String code:new String[]{"STRUCTURALMECHANICS","NONLINEARSTRUCTMATERIALS","OPTIMIZATION","SME","OPTLAB","NONLINEARSTRUCTURALMATERIALS"})
      try {System.out.println("CHECK product "+code+" "+ModelUtil.hasProduct(code));} catch(Exception ex){System.out.println("CHECK unknown "+code);}
    Model m=ModelUtil.create("Strip");
    m.component().create("c",true);m.component("c").geom().create("g",2);
    m.component("c").geom("g").create("r","Rectangle");
    m.component("c").geom("g").feature("r").set("size",new double[]{.008,.001});
    m.component("c").geom("g").run();
    m.component("c").physics().create("s","SolidMechanics","g");
    for (String node:new String[]{"HyperelasticModel","Contact"}) {
      try {m.component("c").physics("s").create("trial",node,node.equals("Contact")?1:2);
        System.out.println("CHECK created "+node);m.component("c").physics("s").feature().remove("trial");}
      catch(Exception ex){System.out.println("CHECK cannot-create "+node+" "+ex.getMessage());}
    }
    m.study().create("std");m.study("std").create("stat","Stationary");
    try{m.study("std").create("sens","Sensitivity");System.out.println("CHECK created Sensitivity");m.study("std").feature().remove("sens");}
    catch(Exception ex){System.out.println("CHECK sensitivity unknown "+ex.getMessage());}
    m.component("c").material().create("mat","Common");
    m.component("c").material("mat").propertyGroup("def").set("youngsmodulus","18[kPa]");
    m.component("c").material("mat").propertyGroup("def").set("poissonsratio","0.30");
    m.component("c").material("mat").propertyGroup("def").set("density","1550[kg/m^3]");
    m.component("c").physics("s").create("fix","Fixed",1);
    m.component("c").physics("s").feature("fix").selection().set(1);
    m.component("c").physics("s").create("mag","WeakContribution",2);
    m.component("c").physics("s").feature("mag").selection().all();
    m.component("c").physics("s").feature("mag").set("weakExpression","0.003[m]*55000[A/m]*bY*test(vX)");
    m.param().set("bY","0.1[mT]");
    m.component("c").mesh().create("mesh","g");m.component("c").mesh("mesh").autoMeshSize(3);
    m.study("std").run();
    m.result().numerical().create("tip","AvLine");m.result().numerical("tip").selection().set(4);
    m.result().numerical("tip").set("expr",new String[]{"v"});
    System.out.println("CHECK tip_m "+m.result().numerical("tip").getReal()[0][0]);
  }
}
