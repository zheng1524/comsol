import com.comsol.model.*;
import com.comsol.model.util.ModelUtil;
import java.util.*;

public class Core {
  static Model m;
  static String inputData(){
    StringBuilder s=new StringBuilder();
    // EMBED_ASCII
    return s.toString();
  }
  static void out(String line){System.out.println( "V4 "+line);}
  static void v(String a,String b){m.component("c").variable("fields").set(a,b);}
  static long tick(){return System.nanoTime();}
  static double sec(long start){return (tick()-start)*1e-9;}
  static String key(double[][] x, int[][] q, int i){
    double a=0,b=0;
    for(int[] p:q){a+=x[0][p[i]];b+=x[1][p[i]];}
    return Math.round(a*1e11)+":"+Math.round(b*1e11);
  }
  static double[][] measure(String tag,String type,int[] sel,String... expr){
    m.result().numerical().create(tag,type);
    NumericalFeature n=m.result().numerical(tag);
    if(sel==null)n.selection().all();else n.selection().set(sel);
    n.set("expr",expr);return n.getReal();
  }
  static int[] ints(Set<Integer> s){int[] r=new int[s.size()];int i=0;for(int j:s)r[i++]=j;return r;}
  public static void main(String[] args) throws Exception {
    out("VERSION "+ModelUtil.getComsolVersion());
    long begin=tick();
    Scanner in=new Scanner(inputData()).useLocale(Locale.US);
    boolean dry=in.nextInt()==1,strip=in.nextInt()==1;
    int K=in.nextInt(),nd=in.nextInt();
    double[][] coord=new double[2][nd];
    for(int i=0;i<nd;i++)for(int j=0;j<2;j++)coord[j][i]=in.nextDouble();
    double[][] M=new double[K][2];
    for(int i=0;i<K;i++)for(int j=0;j<2;j++)M[i][j]=in.nextDouble();
    String[] p=new String[7];
    for(int i=0;i<p.length;i++)p[i]=in.next();
    int nv=in.nextInt(),nq=in.nextInt(),nb=in.nextInt();
    double[][] x=new double[2][nv];int[][] q=new int[4][nq],edge=new int[2][nb];
    int[] k=new int[nq];
    for(int i=0;i<nv;i++)for(int j=0;j<2;j++)x[j][i]=in.nextDouble();
    Map<String,Integer> kind=new HashMap<String,Integer>();
    for(int i=0;i<nq;i++){
      for(int j=0;j<4;j++)q[j][i]=in.nextInt();
      k[i]=in.nextInt();kind.put(key(x,q,i),k[i]);
    }
    Set<String> contact=new HashSet<String>();
    for(int i=0;i<nb;i++){
      edge[0][i]=in.nextInt();edge[1][i]=in.nextInt();contact.add(key(x,edge,i));
    }
    m=ModelUtil.create("Robot");
    m.component().create("c",true);m.component("c").geom().create("g",2);
    MeshSequence mesh=m.component("c").mesh().create("mesh","g");
    mesh.data().setVertex(x);mesh.data().setElem("quad",q);mesh.data().setElemEntity("quad",k);
    mesh.data().createMesh();
    double[][] xx=mesh.getVertex();
    int[][] qq=mesh.getElem("quad"),ee=mesh.getElem("edg");
    int[] dom=mesh.getElemEntity("quad"),bd=mesh.getElemEntity("edg");
    Map<Integer,Integer> map=new TreeMap<Integer,Integer>();Set<Integer> ground=new TreeSet<Integer>();
    if(dom.length!=nq||xx[0].length!=nv)throw new IllegalStateException("mesh size");
    for(int i=0;i<nq;i++){
      int id=kind.get(key(xx,qq,i));int d=dom[i];
      if(map.containsKey(d)&&map.get(d)!=id)throw new IllegalStateException("mixed domain");
      map.put(d,id);
    }
    for(int i=0;i<bd.length;i++)if(contact.contains(key(xx,ee,i)))ground.add(bd[i]);
    int count=0;
    for(int i=0;i<bd.length;i++)if(ground.contains(bd[i]))count++;
    if(count!=nb||ground.isEmpty())throw new IllegalStateException("floor selection");
    int[] floor=ints(ground);
    out("MAP "+map+" bottom "+ground+" nv "+nv+" nq "+nq+" mesh_s "+sec(begin));
    String[] params={"muF","zWidth","ampF","dt4","out4","end4","Mrw"};
    for(int i=0;i<params.length;i++)m.param().set(params[i],p[i]);
    m.param().set("per","0.12[s]");
    m.component("c").variable().create("fields");
    String tag="0";
    for(int d:map.keySet())tag="if(dom=="+d+","+map.get(d)+","+tag+")";
    v("matID",tag);
    // SI numeric widths, one pressure for the single shared J. ID 1 is pure.
    v("xiA","min(x/0.024[m],1-x/0.024[m])"); v("xsA","xiA-0.25");
    v("qqA","(if(xiA<0.25,1-24*xiA^2+112/3*xiA^3,1/12-5*xsA+4*xsA^2+16*xsA^3)-0.125)/0.875");
    v("widthA",strip?"Mrw":"0.0045+0.0004*zWidth*qqA");
    v("wiA","if(matID==1,0,Mrw)");v("wsA","widthA-wiA");
    v("rhoA","wsA*1070+wiA*if(matID==2,2350,if(matID==3,1800,2500))");
    v("gs","wsA*42700/2.98+wiA*if(matID>=4,163000/2.98,12000000/2.6)");
    v("ka","wsA*42700/0.06+wiA*if(matID>=4,163000/0.06,12000000/1.2)");
    v("etaF","0.8*(wsA+if(matID>=4,wiA,0))");
    for(int j=0;j<2;j++){
      String val="0";
      for(int i=0;i<K;i++)val="if(matID=="+(4+i)+","+Double.toString(M[i][j])+","+val+")";
      v(j==0?"mxA":"myA",val);
    }
    v("cycA","t/per-2");v("ramA","max(0,min(1,cycA))");
    v("envA","ampF*ramA^2*(3-2*ramA)");
    v("bxA",strip?"0":"0.5*envA*cos(2*pi*cycA)");
    v("byA",strip?"0.0001":"envA*sin(2*pi*cycA)");
    v("gravA",strip?"0":"9.81*min(1,t/(0.5*per))");
    v("f11","1+ux*1[m]");v("f12","uy*1[m]");v("f21","vx*1[m]");v("f22","1+vy*1[m]");
    v("ja","f11*f22-f12*f21");v("isoA","gs*ja^(-2/3)");
    v("bulkA","1000*pr4-isoA*(1+f11^2+f12^2+f21^2+f22^2)/(3*ja)");
    v("l11","(d(ux,t)*f22-d(uy,t)*f21)*1[m*s]/ja");
    v("l12","(d(uy,t)*f11-d(ux,t)*f12)*1[m*s]/ja");
    v("l21","(d(vx,t)*f22-d(vy,t)*f21)*1[m*s]/ja");
    v("l22","(d(vy,t)*f11-d(vx,t)*f12)*1[m*s]/ja");
    v("s11","2*etaF*l11");v("s12","etaF*(l12+l21)");v("s22","2*etaF*l22");
    v("p11","isoA*f11+(bulkA+s11)*f22-s12*f12-wiA*bxA*mxA");
    v("p12","isoA*f12-(bulkA+s11)*f21+s12*f11-wiA*bxA*myA");
    v("p21","isoA*f21-(bulkA+s22)*f12+s12*f22-wiA*byA*mxA");
    v("p22","isoA*f22+(bulkA+s22)*f11-s12*f21-wiA*byA*myA");
    v("gapA","y/1[m]+v");v("dnA","max(-gapA,0)");v("pnA","2e7*dnA^2/(dnA+1e-6)");
    v("txA","-muF*pnA*tanh(ut*1[s]/0.0005)");
    m.component("c").physics().create("p","WeakFormPDE","g");
    m.component("c").physics("p").field("dimensionless").component(new String[]{"u","v"});
    m.component("c").physics("p").prop("ShapeProperty").set("order",2);
    m.component("c").physics("p").feature("wfeq1").set("weak",new String[]{
      "rhoA*utt*1[s^2]*test(u)+p11*test(ux)*1[m]+p12*test(uy)*1[m]",
      "rhoA*(vtt*1[s^2]+gravA)*test(v)+p21*test(vx)*1[m]+p22*test(vy)*1[m]"});
    m.component("c").physics().create("aux","WeakFormPDE","g");
    m.component("c").physics("aux").field("dimensionless").field("pr4");
    m.component("c").physics("aux").field("dimensionless").component(new String[]{"pr4"});
    if(!"pr4".equals(m.component("c").physics("aux").field("dimensionless").component()[0]))
      throw new IllegalStateException("pressure component");
    m.component("c").physics("aux").prop("ShapeProperty").set("order",1);
    m.component("c").physics("aux").feature("wfeq1").set("weak",new String[]{"1000*(ja-1-1000*pr4/ka)*test(pr4)"});
    if(!strip){
      m.component("c").physics("p").create("floor","WeakContribution",1);
      m.component("c").physics("p").feature("floor").selection().set(floor);
      m.component("c").physics("p").feature("floor").set("weakExpression","-widthA*(txA*test(u)+pnA*test(v))");
    }
    m.study().create("st");m.study("st").create("time","Transient");
    String times="range(0,"+p[4]+","+p[5]+")";
    m.study("st").feature("time").set("tlist",times);
    m.sol().create("sol");m.sol("sol").study("st");m.sol("sol").attach("st");
    m.sol("sol").create("ss","StudyStep");m.sol("sol").feature("ss").set("study","st");
    m.sol("sol").feature("ss").set("studystep","time");m.sol("sol").create("v1","Variables");
    m.sol("sol").feature("v1").set("control","time");m.sol("sol").create("t1","Time");
    SolverFeature f=m.sol("sol").feature("t1");
    f.set("tlist",times);f.set("timemethod","genalpha");f.set("rhoinf",0.5);
    f.set("tstepsgenalpha","manual");f.set("timestepgenalpha",p[3]);f.set("rtol",1e-6);
    f.set("atolglobalmethod","unscaled");f.set("atolglobalvaluemethod","manual");f.set("atolglobal","1e-9");
    f.set("consistent","off");f.create("fc","FullyCoupled");f.feature().remove("fcDef");
    f.feature("fc").set("dtech","auto");f.feature("fc").set("initstep",1.0);f.feature("fc").set("maxiter",16);
    if(dry){
      m.result().numerical().create("testi","Interp");
      m.result().numerical("testi").set("expr",new String[]{"u","v","ut","vt"});
      m.result().numerical("testi").setInterpolationCoordinates(coord);
      out("DRY "+K+" sample "+nd+" weak "+m.component("c").physics("aux").field("dimensionless").field());
      return;
    }
    out("START "+sec(begin));long start=tick();m.sol("sol").runAll();out("SOLVED "+sec(start));long read=tick();
    ArrayList<String> terms=new ArrayList<String>(Arrays.asList("rhoA","rhoA*(x/1[m]+u)","rhoA*gapA","rhoA*ut","rhoA*vt",
      "rhoA*((x/1[m]+u-0.012)*vt-(gapA-0.00435)*ut)","wiA*((f11*mxA+f12*myA)*byA-(f21*mxA+f22*myA)*bxA)",
      "gs","ka","etaF"));
    for(int j=1;j<=3+K;j++){
      String w=j==1?"wsA":"if(matID=="+j+",wiA,0)";
      for(String term:new String[]{"1","x/1[m]","y/1[m]","mxA","myA"})
        terms.add("("+w+")*"+term);
    }
    double[][] body=measure("body","IntSurface",null,terms.toArray(new String[terms.size()]));
    double[][] force=strip?new double[0][]:measure("force","IntLine",floor,
      "if(x<0.012[m],pnA*widthA,0)","if(x>=0.012[m],pnA*widthA,0)","widthA*txA",
      "widthA*txA*ut","widthA*pnA*vt","widthA*pnA*abs(ut)","widthA");
    double[] tt=m.sol("sol").getPVals();
    for(int i=0;i<tt.length;i++){
      String s="DATA "+tt[i];for(double[] a:body)s+=" "+a[i];for(double[] a:force)s+=" "+a[i];out(s);
    }
    m.result().numerical().create("nds","Interp");m.result().numerical("nds").set("expr",new String[]{"u","v","ut","vt"});
    m.result().numerical("nds").setInterpolationCoordinates(coord);
    double[][][] uv=m.result().numerical("nds").getData();
    for(int i=0;i<tt.length;i++){
      StringBuilder s=new StringBuilder("NODE "+i);
      for(int j=0;j<4;j++)for(double a:uv[j][i])s.append(" ").append((float)(a*1000.));
      out(s.toString());
    }
    out("DONE "+sec(read));
  }
}
