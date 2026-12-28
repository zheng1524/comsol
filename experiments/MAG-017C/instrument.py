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
    sa.set("manual_adjcpsteps","on");
    sa.set("adjcpsteps","1024");
    for(String p:sa.properties()){
      try{out("PROPERTY "+p+" "+sa.getString(p)+" "+Arrays.toString(sa.getAllowedPropertyValues(p)));}catch(Exception err){}
    }
    out("SENS SOLVER");
'''
PARAM='''
    m.study("st").feature("sn").set("pname",new String[]{"dtheta17a","dtheta17b","probe17a","probe17b"});
    m.study("st").feature("sn").set("initval",new String[]{"0","0","0","0"});
    m.study("st").feature("sn").set("scale",new String[]{"1","1","1","1"});
'''

def generate(name,end,mode,dt):
    from first import convert
    assert mode in ('adjoint','forward') and end in (.24,.96)
    g=mesh(name)
    x=g['x']*.001;e=g['e'];tb=g['tb']
    rad=np.deg2rad(restore(name)[0]['angles'])
    s=convert((ROOT/'Robot17.java').read_text(encoding='ascii'),'mixed')
    table=solver=export=''
    if mode=='adjoint':
        table,solver,export=FIELDS,STUDY.replace('// PARAM',PARAM),FIELDOUT
        export=export.replace('new String[]{objective}', 'new String[]{objective,"fsens(dtheta17a)","fsens(dtheta17b)","fsens(probe17a)","fsens(probe17b)"}')
        export=export.replace('    m.result().numerical().create("grad16"', '''    double[][] angles17=m.result().numerical("crit").getReal();
    for(int j=1;j<=4;j++)out("ANGLE "+j+" "+angles17[j][angles17[j].length-1]);
    m.result().numerical().create("grad16"''')
    s=s.replace('// PROBE_TABLE',table).replace('// PROBE_SOLVER',solver).replace('// EXPORT',export)
    words=[str(len(x)),str(len(e)),str(len(tb)),str(dt),str(end)]
    words.extend('%.17g'%v for v in x.ravel());words.extend(str(int(v)) for v in e.ravel())
    words.extend('%.17g'%v for v in g['axis']);words.append(str(tb.shape[1]))
    words.extend('%.17g'%v for v in np.r_[1000*g['rho'],g['M'].ravel(),rad,tb.ravel()])
    data=' '.join(words)
    return s.replace('// INPUT','\n'.join('s.append("'+data[k:k+24000]+'");' for k in range(0,len(data),24000))),tb
