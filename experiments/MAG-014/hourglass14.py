"""Q1 non-affine stabilization, with coefficient and dissipation from material.Grid."""
from common import *
def stabilize(s,variance=False):
    h=(HI-LO)/np.array(S['nominal'])/1000
    k=8*S['hourglass']*6/(h@h)
    # In local coordinates r,s,t in [-1,1], h_i h_j u_ij/4 = a_ij + r_k a_ijk.
    # Two-point Gauss integration of the three squares counts a_ijk exactly once.
    # Its test-function form annihilates all affine fields, including rigid motions.
    rows=['    v("tail14","elemavg(2,sft14+rig14)<0.01");',
          '    v("hgG14","if(tail14,elemavg(2,shear10),0)");',
          '    v("hgV14","if(tail14,elemavg(2,vis10),0)");']
    if variance:
        # Same registered cut-cell set in both solves. All original phase values
        # and all original stress, inertia, friction and gravity terms are retained.
        from jacobian14 import lattice
        aa,bb=[lattice(tag) for tag in ('3163_019','3163_019_A')]
        assert np.array_equal(aa[1],bb[1]) and np.array_equal(aa[0],bb[0])
        tails=np.column_stack([a[-1].mean(1)<.01 for a in [aa,bb]])
        pts=aa[4][np.any(tails,axis=1)&~np.all(tails,axis=1)].mean(axis=1)
        index=np.floor((pts-[-1,.2,-13])/h/1000).astype(int)
        for x,y,z in index:
            rows[0]=rows[0][:-3]+f' && (floor(i14/2)!={x} || floor(j14/2)!={y} || floor(k14/2)!={z})");'
        # Variation of 1/2 lambda_bar times the within-cell variance of log(J).
        # The cell mean contribution to its derivative vanishes by orthogonality.
        orig='v("vol10","(lam10*log(det10)-shear10)/det10");'
        extra='v("hgv14","if(tail14,elemavg(2,lam10)*(log(det10)-elemavg(2,log(det10)))/det10,0)");'
        assert s.count(orig)==1
        s=s.replace(orig,extra+'\n    '+orig.replace('/det10','/det10+hgv14'))
    for i,u in enumerate('uvw'):
        for j,l in [(0,1),(0,2),(1,2)]:
            lab='hh'+str(i)+str(j)+str(l)
            rows.append(f'    v("{lab}","{h[j]*h[l]/4:.17g}*d({u}{"xyz"[j]},{"xyz"[l]})*1[m^2]");')
            rows.append(f'    weak[{i}]+="+{k:.17g}*(hgG14*{lab}+hgV14*d({lab},t)*1[s])*test({lab})";')
    match='    m.component("c").physics().create("p",'
    assert s.count(match)==1
    return s.replace(match,'\n'.join(rows)+'\n'+match)

def mixed(s):
    # One algebraic degree of freedom per hex. The constraint belongs to the
    # order-one displacement weak expression to share its volume quadrature.
    s=stabilize(s,True).replace('elemavg(2,log(det10))','ell14')
    marker='    m.component("c").physics("p").feature("wfeq1").set("weak",weak);'
    glue="""    m.component("c").physics().create("q14","WeakFormPDE","g");
    m.component("c").physics("q14").field("dimensionless").field("ell14");
    m.component("c").physics("q14").field("dimensionless").component(new String[]{"ell14"});
    m.component("c").physics("q14").prop("ShapeProperty").set("shapeFunctionType","shdisc");
    m.component("c").physics("q14").prop("ShapeProperty").set("order",0);
    m.component("c").physics("q14").feature("wfeq1").set("weak",new String[]{"0"});
    weak[0]+="+1.e5*(ell14-if(tail14,log(det10),0))*test(ell14)";
"""
    s=s.replace(marker,glue+marker)
    return s
