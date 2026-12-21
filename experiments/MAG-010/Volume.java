import com.comsol.model.*;
import com.comsol.model.util.ModelUtil;
import java.util.*;

public class Volume {
  static Model m;
  static String inputData(){
    StringBuilder s=new StringBuilder();
    // INPUT
    return s.toString();
  }
  static void out(String s){System.out.println("M10 "+s);}
  static void v(String key,String value){m.component("c").variable("vars").set(key,value);}
  static String key(double[][] x,int[][] q,int i){
    StringBuilder k=new StringBuilder();
    for(int j=0;j<3;j++){
      double a=0;for(int[] u:q)a+=x[j][u[i]];
      k.append(Math.round(a*1e10)).append("/");
    }
    return k.toString();
  }
  static double[][] result(String tag,String type,int[] sel,String... expr){
    m.result().numerical().create(tag,type);
    NumericalFeature n=m.result().numerical(tag);
    if(sel==null)n.selection().all();else n.selection().set(sel);
    n.set("expr",expr);return n.getReal();
  }
  static String f(int i,int j){return "ff"+i+j;}
  static String d(int i,int j){return "dd"+i+j;}
  static String cof(int i,int j){
    int a=(i+1)%3,b=(i+2)%3,c=(j+1)%3,e=(j+2)%3;
    return "("+f(a,c)+"*"+f(b,e)+"-"+f(a,e)+"*"+f(b,c)+")";
  }
  static String dot(String[] terms){return "("+String.join("+",terms)+")";}
  public static void main(String[] args) throws Exception{
    long tick=System.nanoTime();
    out("VERSION "+ModelUtil.getComsolVersion());
    Scanner sc=new Scanner(inputData()).useLocale(Locale.US);
    int nv=sc.nextInt(),ne=sc.nextInt(),nf=sc.nextInt();
    String dt=sc.next(),end=sc.next();
    double[][] x=new double[3][nv];int[][] e=new int[8][ne],bf=new int[4][nf];
    int[] mat=new int[ne];
    for(int i=0;i<nv;i++)for(int j=0;j<3;j++)x[j][i]=sc.nextDouble();
    Map<String,Integer> kinds=new HashMap<String,Integer>();
    Set<String> bottom=new HashSet<String>();
    for(int i=0;i<ne;i++){
      for(int j=0;j<8;j++)e[j][i]=sc.nextInt();
      mat[i]=sc.nextInt();kinds.put(key(x,e,i),mat[i]);
    }
    for(int i=0;i<nf;i++){
      for(int j=0;j<4;j++)bf[j][i]=sc.nextInt();
      bottom.add(key(x,bf,i));
    }
    m=ModelUtil.create("Independent");
    m.component().create("c",true);
    m.component("c").geom().create("g",3);
    MeshSequence me=m.component("c").mesh().create("mesh","g");
    me.data().setVertex(x);me.data().setElem("hex",e);me.data().setElemEntity("hex",mat);
    me.data().createMesh();
    double[][] xx=me.getVertex();
    int[][] ee=me.getElem("hex"),qu=me.getElem("quad");
    int[] dom=me.getElemEntity("hex"),bd=me.getElemEntity("quad");
    Map<Integer,Integer> map=new TreeMap<Integer,Integer>();Set<Integer> face=new TreeSet<Integer>();
    if(dom.length!=ne||xx[0].length!=nv)throw new IllegalStateException("volume mesh size");
    for(int i=0;i<ne;i++){
      int k=kinds.get(key(xx,ee,i));
      if(map.containsKey(dom[i])&&map.get(dom[i])!=k)throw new IllegalStateException("mixed domain");
      map.put(dom[i],k);
    }
    for(int i=0;i<bd.length;i++)if(bottom.contains(key(xx,qu,i)))face.add(bd[i]);
    int n=0;for(int b:bd)if(face.contains(b))n++;
    out("MESH nodes "+nv+" hex "+ne+" domains "+map+" bottom "+n+" expected "+nf);
    if(n!=nf)throw new IllegalStateException("bottom selection");
    int[] sel=new int[face.size()];int count=0;for(int b:face)sel[count++]=b;
    m.component("c").variable().create("vars");
    String id="0";
    for(int a:map.keySet())id="if(dom=="+a+","+map.get(a)+","+id+")";
    v("phaseID",id);
    v("massD","if(phaseID==1,1050,if(phaseID==4,1302/1521*1000,2500))");
    v("shear10","if(phaseID==4,12000000/2.6,if(phaseID==1,12000,163000)/2.98)");
    v("lam10","shear10*if(phaseID==4,1.5,49)");
    v("vis10","if(phaseID==4,0,0.8)");
    v("mag10","if(phaseID==2,61900,if(phaseID==3,-61900,0))");
    v("cy10","t/0.120[s]");
    v("ramp10","max(0,min(1,cy10-2))");
    v("env10","ramp10^2*(3-2*ramp10)");
    v("field0","0.015*env10*cos(2*pi*cy10)");
    v("field1","0.030*env10*sin(2*pi*cy10)");
    v("field2","0");
    v("grav10","9.81*min(1,cy10*2)");
    String[] u={"u","v","w"},axis={"x","y","z"};
    for(int i=0;i<3;i++)for(int j=0;j<3;j++){
      v(f(i,j),(i==j?"1+":"")+u[i]+axis[j]+"*1[m]");
      v(d(i,j),"d("+u[i]+axis[j]+",t)*1[m*s]");
    }
    v("det10",f(0,0)+"*"+cof(0,0)+"+"+f(0,1)+"*"+cof(0,1)+"+"+f(0,2)+"*"+cof(0,2));
    v("vol10","(lam10*log(det10)-shear10)/det10");
    v("len10","sqrt(ff01^2+ff11^2+ff21^2)");
    v("nb10","(field0*ff01+field1*ff11)/len10");
    v("chi10","if(phaseID==4,0.01*(pi*25*2.5/1521)/(4e-7*pi),0)");
    for(int i=0;i<3;i++)for(int j=0;j<3;j++){
      String[] q=new String[3];
      for(int k=0;k<3;k++)q[k]=f(k,i)+"*"+d(k,j)+"+"+f(k,j)+"*"+d(k,i);
      v("cc"+i+j,dot(q));
    }
    String[] weak=new String[3];
    for(int i=0;i<3;i++){
      weak[i]="massD*("+u[i]+"tt*1[s^2]"+(i==1?"+grav10":"")+")*test("+u[i]+")";
      for(int j=0;j<3;j++){
        String[] q=new String[3];
        for(int k=0;k<3;k++)q[k]=f(i,k)+"*cc"+k+j;
        String P="shear10*"+f(i,j)+"+vol10*"+cof(i,j)+"+vis10*"+dot(q);
        if(j==0)P+="-mag10*field"+i;
        if(j==1)P+="+chi10*nb10/len10*(field"+i+"-nb10*"+f(i,1)+"/len10)";
        v("pk"+i+j,P);
        weak[i]+="+pk"+i+j+"*test("+u[i]+axis[j]+")*1[m]";
      }
    }
    v("gap10","y/1[m]+v");
    v("dep10","max(0,0.36-1000*gap10)");
    v("pn10","(52000/3)*dep10^3*(1-0.65*vt*1[s]/sqrt(0.03^2+(vt*1[s])^2))");
    v("fr10","-0.55*pn10/sqrt((ut*1[s])^2+(wt*1[s])^2+0.005^2)");
    m.component("c").physics().create("p","WeakFormPDE","g");
    m.component("c").physics("p").field("dimensionless").component(u);
    m.component("c").physics("p").prop("ShapeProperty").set("order",1);
    m.component("c").physics("p").feature("wfeq1").set("weak",weak);
    m.component("c").physics("p").create("wall","WeakContribution",2);
    m.component("c").physics("p").feature("wall").selection().set(sel);
    m.component("c").physics("p").feature("wall").set("weakExpression",
      "-pn10*test(v)-fr10*1[s]*(ut*test(u)+wt*test(w))");
    String times="range(0,0.003,"+end+")";
    m.study().create("st");m.study("st").create("time","Transient");
    m.study("st").feature("time").set("tlist",times);
    m.sol().create("sol");m.sol("sol").study("st");m.sol("sol").attach("st");
    m.sol("sol").create("ss","StudyStep");m.sol("sol").feature("ss").set("study","st");
    m.sol("sol").feature("ss").set("studystep","time");m.sol("sol").create("v1","Variables");
    m.sol("sol").feature("v1").set("control","time");m.sol("sol").create("t1","Time");
    SolverFeature sf=m.sol("sol").feature("t1");
    sf.set("tlist",times);sf.set("timemethod","genalpha");sf.set("rhoinf",0.5);
    sf.set("tstepsgenalpha","manual");sf.set("timestepgenalpha",dt);sf.set("rtol",1e-6);
    sf.set("atolglobalmethod","unscaled");sf.set("atolglobalvaluemethod","manual");sf.set("atolglobal","1e-9");
    sf.set("consistent","off");sf.create("fc","FullyCoupled");sf.feature().remove("fcDef");
    sf.feature("fc").set("dtech","auto");sf.feature("fc").set("initstep",1.);sf.feature("fc").set("maxiter",16);
    out("START "+dt+" "+end);m.sol("sol").runAll();
    out("SOLVED "+(System.nanoTime()-tick)*1e-9);
    double[][] body=result("body","IntVolume",null,"massD","massD*(x/1[m]+u)","massD*gap10",
        "massD*(z/1[m]+w)","if(phaseID==2,mag10,0)","if(phaseID==3,mag10,0)",
        "mag10*(ff00*field1-ff10*field0)","if(phaseID==4,1,0)","if(phaseID==4,det10,0)");
    double[][] floor=result("floor","IntSurface",sel,"pn10","if(x<0.023[m],pn10,0)",
        "pn10*x/1[m]","fr10*ut*1[s]","fr10*(ut^2+wt^2)*1[s^2]");
    double[] tt=m.sol("sol").getPVals();
    for(int i=0;i<tt.length;i++){
      String s="DATA "+tt[i];for(double[] a:body)s+=" "+a[i];for(double[] a:floor)s+=" "+a[i];out(s);
    }
    m.result().numerical().create("nds","Interp");
    m.result().numerical("nds").set("expr",new String[]{"u","v","w"});
    m.result().numerical("nds").setInterpolationCoordinates(x);
    double[][][] uv=m.result().numerical("nds").getData();
    for(int i=0;i<tt.length;i++){
      StringBuilder s=new StringBuilder("NODE "+i);
      for(int j=0;j<3;j++)for(double a:uv[j][i])s.append(" ").append(Math.round(a*1e6));
      out(s.toString());
    }
    out("DONE "+(System.nanoTime()-tick)*1e-9);
  }
}
