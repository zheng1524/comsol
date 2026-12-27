"""Inject diagnostics or material controls into the common dynamics template."""
from mapping import *
from control import *
STUDY='''
    m.component("c").cpl().create("tot16","Integration");
    m.component("c").cpl("tot16").selection().all();
    m.component("c").cpl("tot16").set("intorder",2);
    v("mx16","massD*(1000*x/1[m]+1000*u)");
    m.variable().create("gv16");
    m.variable("gv16").set("score16","c.tot16(c.mx16)/c.tot16(c.massD)");
    String objective="score16";
    m.study("st").create("sn","Sensitivity");
    m.study("st").feature("sn").set("gradientMethod","adjoint");
    m.study("st").feature("sn").set("gradientStep","time");
    // PARAM
    m.study("st").feature("sn").set("optobj",objective);
    out("SENS STUDY");
    sf.create("sa16","Sensitivity");
    SolverFeature sa=sf.feature("sa16");
    sa.set("sensmethod","adjoint");
    sa.set("sensfunc",objective);
    sa.set("tstepssens","fromforward");
    for(String p:sa.properties()){
      try{out("PROPERTY "+p+" "+sa.getString(p)+" "+Arrays.toString(sa.getAllowedPropertyValues(p)));}catch(Exception err){}
    }
    out("SENS SOLVER");
'''
PARAM='''
    m.study("st").feature("sn").set("pname",new String[]{"ctrl16"});
    m.study("st").feature("sn").set("initval",new String[]{"0"});
    m.study("st").feature("sn").set("scale",new String[]{"1"});
'''
SCALAR='''
    m.param().set("ctrl16","0");
    v("a14q0","tab14q0(idx14)*(1+ctrl16*(i14/64-0.5))");
    out("SENS PARAM");
'''
RESULT='''
    m.result().numerical().create("grad16","EvalGlobal");
    NumericalFeature gr=m.result().numerical("grad16");
    gr.set("expr",new String[]{objective,"fsens(ctrl16)"});
    for(double[] a:gr.getReal())out("TERMINAL "+Arrays.toString(a));
'''
LOOK='''
    m.component("c").common().create("cv16","ControlVariableField");
    for(String p:m.component("c").common("cv16").properties()){
      try{out("FIELD "+p+" "+m.component("c").common("cv16").getString(p));}catch(Exception err){out("FIELD "+p);}
    }
    out("DONE inspection");return;
'''
def generate(name,end,mode,dt):
    g=mesh(name)
    x=g['x']*.001;e=g['e'];tb=g['tb'];s=(ROOT/'Robot16.java').read_text(encoding='ascii')
    if '-' in mode:
        from first import convert
        form,mode=mode.split('-')
        s=convert(s,form)
    table=solver=export=''
    if mode=='scalar':table,solver,export=SCALAR,STUDY.replace('// PARAM',PARAM),RESULT
    elif mode in ('field','longfield'):
        table,solver,export=FIELDS,STUDY,FIELDOUT
        if mode=='longfield':
            solver=solver.replace('    for(String p:sa.properties()){', """
    sa.set("manual_adjcpsteps","on");
    sa.set("adjcpsteps","1024");
    for(String p:sa.properties()){""")
    elif mode in ('tag','cross'):
        table=FIELDS
        solver=STUDY
        export=FIELDOUT
        if mode=='tag':
            solver=solver.replace('m.variable().create("gv16");','v("tag16","sin(1.234*idx14)*del8"); m.variable().create("gv16");').replace('c.tot16(c.massD)"','c.tot16(c.massD)+1e6*c.tot16(c.tag16)"')
        else:
            table+="""m.param().set("ctrl16","0");
    for(int j=0;j<9;j++)v("a14q"+j,"tab14q"+j+"(idx14)*(1+ctrl16*sin(1.234*idx14))+del"+j);
    """
            solver=STUDY.replace('// PARAM',PARAM)
            export=FIELDOUT.replace('new String[]{objective}', 'new String[]{objective,"fsens(ctrl16)"}').replace('    m.result().numerical().create("grad16"','    out("SCALAR "+Arrays.toString(m.result().numerical("crit").getReal()[1])); m.result().numerical().create("grad16"')
    elif mode=='look':s=s.split('// PROBE_TABLE')[0]+LOOK+'}}'
    elif mode=='extended':
        assert name=='cores_plus' and end==.96
        assert s.count('set("maxiter",16)')==1
        s=s.replace('set("maxiter",16)','set("maxiter",48)')
    else:assert mode=='forward'
    s=s.replace('// PROBE_TABLE',table).replace('// PROBE_SOLVER',solver).replace('// EXPORT',export)
    words=[str(len(x)),str(len(e)),str(len(tb)),str(dt),str(end)]
    words.extend('%.17g'%v for v in x.ravel());words.extend(str(int(v)) for v in e.ravel())
    words.extend('%.17g'%v for v in g['axis']);words.append(str(tb.shape[1]))
    words.extend('%.17g'%v for v in np.r_[1000*g['rho'],g['M'].ravel(),tb.ravel()])
    data=' '.join(words)
    return s.replace('// INPUT','\n'.join('s.append("'+data[k:k+24000]+'");' for k in range(0,len(data),24000))),tb
