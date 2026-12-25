import com.comsol.model.*;
import com.comsol.model.util.ModelUtil;
import java.util.*;

public class Pair14 {
  static Model m;
  static String inputData(){
    StringBuilder s=new StringBuilder();
    // INPUT
    return s.toString();
  }
  static void out(String s){System.out.println("M14 "+s);}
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
    n.set("expr",expr);n.set("intorder","2");return n.getReal();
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
    int nv=sc.nextInt(),ne=sc.nextInt(),nt=sc.nextInt();
    String dt=sc.next(),end=sc.next();
    double[][] x=new double[3][nv];int[][] e=new int[8][ne];
    for(int i=0;i<nv;i++)for(int j=0;j<3;j++)x[j][i]=sc.nextDouble();
    for(int i=0;i<ne;i++)for(int j=0;j<8;j++)e[j][i]=sc.nextInt();
    double[] rho=new double[5],M=new double[4];
    for(int i=0;i<5;i++)rho[i]=sc.nextDouble();
    for(int i=0;i<4;i++)M[i]=sc.nextDouble();
    String[][][] tables=new String[9][nt][2];
    for(int i=0;i<nt;i++)for(int j=0;j<9;j++){
       tables[j][i][0]=Integer.toString(i+1);tables[j][i][1]=sc.next();
    }
    m=ModelUtil.create("Pair");
    m.component().create("c",true);
    m.component("c").geom().create("g",3);
    MeshSequence me=m.component("c").mesh().create("mesh","g");
    int[] dom=new int[ne];Arrays.fill(dom,1);
    me.data().setVertex(x);me.data().setElem("hex",e);me.data().setElemEntity("hex",dom);
    me.data().createMesh();
    double[][] xx=me.getVertex();int[][] ee=me.getElem("hex");
    if(xx[0].length!=nv||ee[0].length!=ne)throw new IllegalStateException("mesh dimensions");
    Set<String> cells=new HashSet<String>();
    for(int i=0;i<ne;i++)cells.add(key(x,e,i));
    for(int i=0;i<ne;i++)if(!cells.remove(key(xx,ee,i)))throw new IllegalStateException("cell mismatch");
    out("MESH "+nv+" "+ne);
    m.component("c").variable().create("vars");
    v("i14","floor((1000*x/1[m]+1)*64/102)");
    v("j14","floor((1000*y/1[m]-0.2)*12/20)");
    v("k14","floor((1000*z/1[m]+13)*16/26)");
    v("idx14","1+(i14*12+j14)*16+k14");
    for(int j=0;j<9;j++){
      String cname="tab14q"+j;
      m.func().create(cname,"Interpolation");
      m.func(cname).set("source","table");m.func(cname).set("funcname",cname);
      m.func(cname).set("interp","linear");m.func(cname).set("table",tables[j]);
      String[][] recovered=m.func(cname).getStringMatrix("table");
      if(recovered.length!=nt)throw new IllegalStateException("table length");
      double sum=0,err=0;
      for(int i=0;i<nt;i++){
        double a=Double.parseDouble(recovered[i][1]);sum+=a;
        err=Math.max(err,Math.abs(a-Double.parseDouble(tables[j][i][1])));
      }
      out("IMPORT "+j+" "+sum+" "+err);
      v("a14q"+j,cname+"(idx14)");
    }
    if(Double.parseDouble(end)==0.){out("STATIC OK");return;}
    String[] mass=new String[5];
    for(int i=0;i<5;i++)mass[i]=rho[i]+"*a14q"+i;
    v("massD",dot(mass));
    v("sft14","a14q0+a14q1+a14q2");
    v("rig14","a14q3+a14q4");
    v("softG","(42700*a14q0+102100*(a14q1+a14q2))/2.98");
    v("insertG","12000000*rig14/2.6");
    v("shear10","softG+insertG");
    v("lam10","49*softG+1.5*insertG");
    v("vis10","0.8*sft14");
    v("ma14",M[0]+"*a14q1+("+M[2]+")*a14q2");
    v("mb14",M[1]+"*a14q1+("+M[3]+")*a14q2");
    v("cy10","t/0.120[s]");
    v("ramp10","max(0,min(1,cy10-2))");
    v("env10","ramp10^2*(3-2*ramp10)");
    v("field0","sqrt(562.5)*0.001*env10*cos(2*pi*cy10)");
    v("field1","sqrt(562.5)*0.001*env10*sin(2*pi*cy10)");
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
    v("chi10","0.01*a14q3/(4e-7*pi)");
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
        if(j==0)P+="-ma14*field"+i;
        if(j==1)P+="-mb14*field"+i;
        if(j==1)P+="+chi10*nb10/len10*(field"+i+"-nb10*"+f(i,1)+"/len10)";
        v("pk"+i+j,P);
        weak[i]+="+pk"+i+j+"*test("+u[i]+axis[j]+")*1[m]";
      }
    }
v("gap10","y/1[m]+v");
    String[] sumN=new String[4];
    for(int l=0;l<4;l++){
      v("oy14"+l,"(0.2+(j14+"+((l+.5)/4)+")*20/12-1000*y/1[m])");
      sumN[l]="a14q"+(5+l)+"*max(0,0.36-1000*gap10-oy14"+l+"*ff11)^2";
    }
    v("pn10","1.04e8*"+dot(sumN)+"*(1-0.65*vt*1[s]/sqrt(0.03^2+(vt*1[s])^2))");
    v("fr10","-0.52*pn10/sqrt((ut*1[s])^2+(wt*1[s])^2+0.005^2)");
    weak[0]+="-fr10*ut*1[s]*test(u)";
    weak[1]+="-pn10*test(v)";
    weak[2]+="-fr10*wt*1[s]*test(w)";
    m.component("c").physics().create("p","WeakFormPDE","g");
    m.component("c").physics("p").field("dimensionless").component(u);
    m.component("c").physics("p").prop("ShapeProperty").set("order",1);
    m.component("c").physics("p").feature("wfeq1").set("weak",weak);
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
    double[][] body=result("body","IntVolume",null,"massD","massD*(x/1[m]+u)","massD*gap10","massD*(z/1[m]+w)",
       "ma14","mb14","pn10","if(x<0.05[m],pn10,0)","pn10*x/1[m]","fr10*ut*1[s]","fr10*(ut^2+wt^2)*1[s^2]",
       "a14q3*det10","a14q4*det10");
    double[] tt=m.sol("sol").getPVals();
    for(int i=0;i<tt.length;i++){
      String s="DATA "+tt[i];for(double[] a:body)s+=" "+a[i];out(s);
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
