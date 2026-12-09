import com.comsol.model.*;
import com.comsol.model.util.*;
import com.comsol.model.physics.*;
public class InspectBeam {
    static void show(PhysicsFeature f) {
        System.out.println("NODE "+f.tag()+" "+f.getType());
        for(String key:f.properties()) {
            try {
                System.out.println("PROP "+key+" "+java.util.Arrays.toString(f.getStringArray(key))+" OPTIONS "+java.util.Arrays.toString(f.getAllowedPropertyValues(key)));
            } catch(Exception e) {System.out.println("PROP "+key);}
        }
    }
    public static Model run() {
        Model m=ModelUtil.create("Probe");
        m.component().create("c",true);
        m.component("c").geom().create("g",2);
        m.component("c").geom("g").create("p","Polygon");
        m.component("c").geom("g").feature("p").set("type","open");
        m.component("c").geom("g").feature("p").set("x",new double[]{0,0.04});
        m.component("c").geom("g").feature("p").set("y",new double[]{0,0});
        m.component("c").geom("g").run();
        m.component("c").physics().create("b","HermitianBeam","g");
        Physics b=m.component("c").physics("b");
        for(String tag:b.feature().tags()) show(b.feature(tag));
        b.create("load","EdgeLoad",1);
        show(b.feature("load"));
        return m;
    }
    public static void main(String[] args) {run();}
}
