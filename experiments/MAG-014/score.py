from labels import *
def compare():
    assert read(C/'sealed.json')
    s=Space(observations(SRC));ug=unitvec(load(C/'source_label.npz')['g'])
    fixed=unitvec(nd.gaussian_filter(s.L(ug),3./H,mode='constant'))
    rows=[]
    for tag in (SRC,A,TGT):
        o=observations(tag);b=Space(o)
        g=signed(tag,o);u=unitvec(g)
        actions=dict(M0=unitvec(b.P(ug)),M1=unitvec(b.pull(fixed)),M2=load(C/(tag+'.npz'))['direction'],M3=u)
        pack(C/(tag+'_graded.npz'),g=g,**actions)
        for k,v in actions.items():
            d=b.L(v)
            x=d.sum((1,2));c=u@v
            r=dict(parent=tag,method=k,cos=c,E=c*c,slope=g@v,x_add=X[np.argmax(x)],x_remove=X[np.argmin(x)],profile=x,norm=np.linalg.norm(g))
            print(tag,k,round(c,6),round(c*c,6),r['x_add'],r['x_remove'])
            rows.append(r)
    a,t=rows[6],rows[10]
    record(C/'score.json',dict(rows=rows,D=bool(a['cos']>0 and a['E']>=.5),target_gate=bool(t['cos']>0 and t['E']>=.3 and t['E']>=max(r['E'] for r in rows[8:10])+.1),
       gap=t['E']-max(r['E'] for r in rows[8:10]),sealed=filehash(C/'sealed.json')))
if __name__=='__main__':compare()
