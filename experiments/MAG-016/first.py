"""First-order state variants. Physical coefficients and contact functions unchanged."""
def convert(s,kind):
    if kind=='second':return s
    assert kind in ('mixed','ode')
    # ru,rv,rw are independent velocity unknowns. All velocity terms use this same field.
    s=s.replace('"+u[i]+"tt*1[s^2]', 'r"+u[i]+"t*1[s]')
    s=s.replace('"d("+u[i]+axis[j]+",t)*1[m*s]"','"r"+u[i]+axis[j]+"*1[m]"')
    for v in 'uvw':
        s=s.replace(v+'t*1[s]', 'r'+v).replace(v+'t^2','r'+v+'^2')
    s=s.replace('(ru^2+rw^2)*1[s^2]', '(ru^2+rw^2)')
    import re
    for lab,body in re.findall(r'v\("(hh\d\d\d)","([^"]+)"\);',s):
        stmt='v("'+lab+'","'+body+'");'
        s=s.replace(stmt,stmt+'\n    v("r'+lab+'","'+body.replace('d(','d(r')+'");').replace('d('+lab+',t)*1[s]','r'+lab)
    s=s.replace('    m.component("c").physics().create("q14"', '''    m.component("c").physics().create("vel","WeakFormPDE","g");
    m.component("c").physics("vel").field("dimensionless").field("ru");
    String[] vel={"ru","rv","rw"},kin=new String[3];
    m.component("c").physics("vel").field("dimensionless").component(vel);
    m.component("c").physics("vel").prop("ShapeProperty").set("order",1);
    for(int i=0;i<3;i++){
      // enforce u_t = r in the same Q1 space, kinematic mass block independent of shape
      kin[i]="1e6*("+u[i]+"t*1[s]-"+vel[i]+")*test("+u[i]+")";
      for(String name:u)weak[i]=weak[i].replace("test("+name,"test(r"+name);
      weak[i]=weak[i].replace("test(hh","test(rhh");
    }
    m.component("c").physics("vel").feature("wfeq1").set("weak",kin);
    m.component("c").physics().create("q14"''')
    if kind=='ode':
        s=s[:s.index('    m.component("c").physics().create("q14"')]+s[s.index('    m.component("c").physics("p").feature("wfeq1")'):]
        s=s.replace('log(det10)-ell14','log(det10)-elemavg(2,log(det10))')
    return s
