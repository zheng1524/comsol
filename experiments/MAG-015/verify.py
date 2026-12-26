"""No solves, including tests. Use measured maps, and an algebraic quadratic with known projection."""
from optimize import *
def verify():
    doc=read(PLAN/'R1_directions.json')
    m=Measure(doc['parent'])
    A,M=measure_span(m,doc)
    g=np.zeros((4,4))
    g[0,:2]=1
    g[1,0]=1
    a,b,info=project_pair(np.eye(4),g,[0,*P['guard'][1:]])
    np.testing.assert_allclose(b,[0,a[1],0,0],atol=1e-13)
    assert info['active']==['tilt']
    basis=np.array([t['coefficients'] for t in doc['rows']])
    tests=[]
    for v in [-np.ones(4),np.array([1.,-.6,.8,-.55]),np.array([-.6,.5,-.4,1.])]:
        c,u,r=m.scaled(v@basis,.014)
        k=np.linalg.solve(M,A@u)
        res=np.linalg.norm(u-k@A)/np.linalg.norm(u)
        z=q=None
        d,t,_=move(m.d,m.a,c)
        assert r['geometry']['ok'] and res<.35 and r['peak']<.2
        assert all(np.mean(b!=b[:,:,::-1])>0 for b in [x>0 for x in t])
        tests.append(dict(geometry=True,rms=r['rms'],peak=r['peak'],gap=r['geometry']['min_gap'],residual=res,
                          asymmetry=r['geometry']['asymmetry']))
    names=['impact']+[p.stem for p in AUD.glob('*.json') if p.stem!='impact']
    audits=[]
    for label in names:
        check=readout(label)
        tr=load(OUT/'tracks'/(label+'.npz'))
        r=read(TRIAL/(label+'.json'))
        assert r['state']=='solved' and r['code']==check['code']
        xx=mesh(check['name']);u=tr['nm']*1e-6
        cm=np.einsum('i,tij->tj',xx['mass'],xx['x']+u)/xx['mass'].sum()
        assert abs(cm-tr['cm']).max()<.000001
        if check['frames']==321:
            assert abs((cm[-1,0]-cm[160,0])/4-check['values'][0])<.0000003
        audits.append(dict(label=label,frames=len(cm),error=abs(cm-tr['cm']).max()))
    return dict(source='geometry and algebra self-check only, no simulation calls',condition=np.linalg.cond(M),
                instantaneous_move_tests=tests,qp_projection=True,tracks=audits)
if __name__=='__main__':
    print(json.dumps(verify(),ensure_ascii=False,indent=1,default=native))
