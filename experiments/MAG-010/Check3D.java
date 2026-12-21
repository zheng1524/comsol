import com.comsol.model.*;
import com.comsol.model.util.ModelUtil;
public class Check3D {
  public static void main(String[] args){
    System.out.println("M10 VERSION "+ModelUtil.getComsolVersion());
    Model m=ModelUtil.create("Test");
    m.component().create("c",true);
    m.component("c").geom().create("g",3);
    MeshSequence me=m.component("c").mesh().create("mesh","g");
    double[][] p={{0,1,0,1,0,1,0,1},{0,0,1,1,0,0,1,1},{0,0,0,0,1,1,1,1}};
    int[][] q={{0},{1},{2},{3},{4},{5},{6},{7}};
    me.data().setVertex(p);me.data().setElem("hex",q);me.data().setElemEntity("hex",new int[]{1});
    me.data().createMesh();
    m.component("c").physics().create("p","WeakFormPDE","g");
    m.component("c").physics("p").field("dimensionless").component(new String[]{"u","v","w"});
    System.out.println("M10 MESH "+me.getVertex()[0].length+" "+me.getElem("quad")[0].length);
  }
}
