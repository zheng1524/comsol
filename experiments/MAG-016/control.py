"""Broken linear controls, one independent degree of freedom per hex corner and table column."""
FIELDS='''
    for(int i=0;i<9;i++){
      String tag="ct"+i, var="del"+i;
      m.component("c").common().create(tag,"ControlVariableField");
      m.component("c").common(tag).selection().all();
      m.component("c").common(tag).set("name",var);
      m.component("c").common(tag).set("shapeFunctionType","shdisc");
      m.component("c").common(tag).set("order","1");
      m.component("c").common(tag).set("useBounds",false);
      v("a14q"+i,"tab14q"+i+"(idx14)+"+var);
    }
    out("SENS MATERIAL 9");
'''
FIELDOUT='''
    double[][] ga=new double[3][ne*8];
    for(int r=0;r<ne;r++)for(int j=0;j<3;j++){
      double a=1,b=-1;
      for(int h=0;h<8;h++){double y=x[j][e[h][r]];a=Math.min(a,y);b=Math.max(b,y);}
      for(int h=0;h<8;h++)ga[j][r*8+h]=(a+b+(2*((h>>j)&1)-1)*(b-a)/Math.sqrt(3))/2;
    }
    m.result().numerical().create("crit","EvalGlobal");
    m.result().numerical("crit").set("expr",new String[]{objective});
    out("TERMINAL "+Arrays.toString(m.result().numerical("crit").getReal()[0]));
    m.result().numerical().create("grad16","Interp");
    NumericalFeature gr=m.result().numerical("grad16");
    String[] exprs=new String[9];
    for(int i=0;i<9;i++)exprs[i]="fsens(del"+i+")";
    gr.set("expr",exprs);
    gr.setInterpolationCoordinates(ga);
    gr.set("solnum",new int[]{1,m.sol("sol").getPVals().length});
    double[][][] grad=gr.getData();
    for(int i=0;i<9;i++)for(int j=0;j<grad[i].length;j++){
      StringBuilder o=new StringBuilder("MAT "+i+" "+j);
      for(double z:grad[i][j])o.append(" ").append(z);
      out(o.toString());
    }
'''
