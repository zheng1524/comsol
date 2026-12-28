import com.comsol.model.*;
import com.comsol.model.util.ModelUtil;
import java.util.*;

public class Robot17 {
  static Model m;
  static String inputData(){
    StringBuilder s=new StringBuilder();
    // INPUT
    return s.toString();
  }
  static void out(String s){System.out.println("M17 "+s);}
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
    try{out("LICENSE "+ModelUtil.hasProduct("OPTIMIZATION"));}catch(Exception e){out("LICENSE unknown");}
    out("CHECK_S "+(System.nanoTime()-tick)*1e-9);
    out("VERSION "+ModelUtil.getComsolVersion());
    Scanner sc=new Scanner(inputData()).useLocale(Locale.US);
    int nv=sc.nextInt(),ne=sc.nextInt(),nt=sc.nextInt();
    String dt=sc.next(),end=sc.next();
    double[][] x=new double[3][nv];int[][] e=new int[8][ne];
    for(int i=0;i<nv;i++)for(int j=0;j<3;j++)x[j][i]=sc.nextDouble();
    for(int i=0;i<ne;i++)for(int j=0;j<8;j++)e[j][i]=sc.nextInt();
    double[] axis15={sc.nextDouble(),sc.nextDouble(),sc.nextDouble()};
    int cols=sc.nextInt();
    double[] rho=new double[5],M=new double[4];
    for(int i=0;i<5;i++)rho[i]=sc.nextDouble();
    for(int i=0;i<4;i++)M[i]=sc.nextDouble();
    double[] th17={sc.nextDouble(),sc.nextDouble()},dm17=new double[4];
    double h17=1.e-5;
    for(int k=0;k<2;k++){
      double a=th17[k];
      if(Math.abs(M[2*k]-105000*Math.cos(a))>1.e-8 || Math.abs(M[2*k+1]-105000*Math.sin(a))>1.e-8)
        throw new IllegalArgumentException("Input M");
      dm17[2*k]=105000*(Math.cos(a+h17)-Math.cos(a-h17))/(2*h17);
      dm17[2*k+1]=105000*(Math.sin(a+h17)-Math.sin(a-h17))/(2*h17);
      out("INPUTM "+(k+1)+" "+a+" "+M[2*k]+" "+M[2*k+1]);
    }
    String[][][] tables=new String[cols][nt][2];
    for(int i=0;i<nt;i++)for(int j=0;j<cols;j++){
       tables[j][i][0]=Integer.toString(i+1);tables[j][i][1]=sc.next();
    }
    m=ModelUtil.create("Robot");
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
    for(int j=0;j<cols;j++){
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
    // PROBE_TABLE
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
    for(int k=0;k<2;k++){
      String z=k==0?"a":"b";
      m.param().set("dtheta17"+z,"0");
      m.param().set("probe17"+z,"0");
      v("m17"+z+"x","105000*cos(("+th17[k]+")+dtheta17"+z+")");
      v("m17"+z+"y","105000*sin(("+th17[k]+")+dtheta17"+z+")");
    }
    v("ma14","m17ax*a14q1+m17bx*a14q2");
    v("mb14","m17ay*a14q1+m17by*a14q2");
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
    v("hgv14","if(tail14,elemavg(2,lam10)*(log(det10)-ell14)/det10,0)");
    v("vol10","(lam10*log(det10)-shear10)/det10+hgv14");
    for(int i=0;i<3;i++){
      String[] a=new String[3];
      for(int j=0;j<3;j++) a[j]="("+axis15[j]+")*"+f(i,j);
      v("ba15"+i,dot(a));
    }
    v("len10","sqrt(ba150^2+ba151^2+ba152^2)");
    v("nb10","(field0*ba150+field1*ba151+field2*ba152)/len10");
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
        // Zero-amplitude check. Differentiate the applied stress along FD directions of M.
        if(j<2)P+="-field"+i+"*(probe17a*("+dm17[j]+")*a14q1+probe17b*("+dm17[j+2]+")*a14q2)";
        P+="+("+axis15[j]+")*chi10*nb10/len10*(field"+i+"-nb10*ba15"+i+"/len10)";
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
    v("tail14","a14q9>0.5");
    v("hgG14","if(tail14,elemavg(2,shear10),0)");
    v("hgV14","if(tail14,elemavg(2,vis10),0)");
    v("hh001","2.6562500000000002e-06*d(ux,y)*1[m^2]");
    weak[0]+="+1130874.6335810211*(hgG14*hh001+hgV14*d(hh001,t)*1[s])*test(hh001)";
    v("hh002","2.5898437499999998e-06*d(ux,z)*1[m^2]");
    weak[0]+="+1130874.6335810211*(hgG14*hh002+hgV14*d(hh002,t)*1[s])*test(hh002)";
    v("hh012","2.7083333333333334e-06*d(uy,z)*1[m^2]");
    weak[0]+="+1130874.6335810211*(hgG14*hh012+hgV14*d(hh012,t)*1[s])*test(hh012)";
    v("hh101","2.6562500000000002e-06*d(vx,y)*1[m^2]");
    weak[1]+="+1130874.6335810211*(hgG14*hh101+hgV14*d(hh101,t)*1[s])*test(hh101)";
    v("hh102","2.5898437499999998e-06*d(vx,z)*1[m^2]");
    weak[1]+="+1130874.6335810211*(hgG14*hh102+hgV14*d(hh102,t)*1[s])*test(hh102)";
    v("hh112","2.7083333333333334e-06*d(vy,z)*1[m^2]");
    weak[1]+="+1130874.6335810211*(hgG14*hh112+hgV14*d(hh112,t)*1[s])*test(hh112)";
    v("hh201","2.6562500000000002e-06*d(wx,y)*1[m^2]");
    weak[2]+="+1130874.6335810211*(hgG14*hh201+hgV14*d(hh201,t)*1[s])*test(hh201)";
    v("hh202","2.5898437499999998e-06*d(wx,z)*1[m^2]");
    weak[2]+="+1130874.6335810211*(hgG14*hh202+hgV14*d(hh202,t)*1[s])*test(hh202)";
    v("hh212","2.7083333333333334e-06*d(wy,z)*1[m^2]");
    weak[2]+="+1130874.6335810211*(hgG14*hh212+hgV14*d(hh212,t)*1[s])*test(hh212)";
    m.component("c").physics().create("p","WeakFormPDE","g");
    m.component("c").physics("p").field("dimensionless").component(u);
    m.component("c").physics("p").prop("ShapeProperty").set("order",1);
    m.component("c").physics().create("q14","WeakFormPDE","g");
    m.component("c").physics("q14").field("dimensionless").field("ell14");
    m.component("c").physics("q14").field("dimensionless").component(new String[]{"ell14"});
    m.component("c").physics("q14").prop("ShapeProperty").set("shapeFunctionType","shdisc");
    m.component("c").physics("q14").prop("ShapeProperty").set("order",0);
    m.component("c").physics("q14").feature("wfeq1").set("weak",new String[]{"0"});
    weak[0]+="+1.e5*(ell14-if(tail14,log(det10),0))*test(ell14)";
    m.component("c").physics("p").feature("wfeq1").set("weak",weak);
    String times="range(0,0.003,"+end+")";
    m.study().create("st");m.study("st").create("time","Transient");
    m.study("st").feature("time").set("tlist",times);
    m.sol().create("sol");m.sol("sol").study("st");m.sol("sol").attach("st");
    m.sol("sol").create("ss","StudyStep");m.sol("sol").feature("ss").set("study","st");
    m.sol("sol").feature("ss").set("studystep","time");m.sol("sol").create("v1","Variables");
    m.sol("sol").feature("v1").set("control","time");m.sol("sol").create("t1","Time");
    SolverFeature sf=m.sol("sol").feature("t1");
    sf.set("tlist",times);sf.set("timemethod","bdf");sf.set("bdforder","2");
    sf.set("tstepsbdf","manual");sf.set("timestepbdf",dt);sf.set("rtol",1e-6);
    sf.set("atolglobalmethod","unscaled");sf.set("atolglobalvaluemethod","manual");sf.set("atolglobal","1e-9");
    sf.set("consistent","off");sf.create("fc","FullyCoupled");sf.feature().remove("fcDef");
    sf.feature("fc").set("dtech","auto");sf.feature("fc").set("initstep",1.);sf.feature("fc").set("maxiter",48);
    // PROBE_SOLVER
    out("START "+dt+" "+end);long solveTick=System.nanoTime();m.sol("sol").runAll();
    out("SOLVE_S "+(System.nanoTime()-solveTick)*1e-9);
    out("SOLVED "+(System.nanoTime()-tick)*1e-9);
    // EXPORT
    double[][] body=result("body","IntVolume",null,"massD","massD*(x/1[m]+u)","massD*gap10","massD*(z/1[m]+w)",
       "ma14","mb14","pn10","if(x<0.05[m],pn10,0)","pn10*x/1[m]","fr10*ut*1[s]","fr10*(ut^2+wt^2)*1[s^2]",
       "a14q3*det10","a14q4*det10","pn10*abs(wt*1[s])",
       "massD*rv","a14q1","a14q2","m17ax*a14q1","m17ay*a14q1","m17bx*a14q2","m17by*a14q2");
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
      for(int j=0;j<3;j++)for(double a:uv[j][i])s.append(" ").append(Math.round(a*1e9));
      out(s.toString());
    }
    out("DONE "+(System.nanoTime()-tick)*1e-9);
  }
}
