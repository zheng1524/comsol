"""Same design, same material table, same relative cycle indices. No new runs."""
from paths_e import *
B=E.parent/'MAG-017B'/'study'
def compare():
    items=[];ends=[]
    for q in table(B/'motion.csv'):
        n=q['name']
        if n not in ('B0','C0','D0','R0'):continue
        tag=q['label']
        run=load_json(B/'runs'/(tag+'.json'))
        current=load_json(S/'metrics'/(n+'.json'))
        assert run['key']==current['key'] and run['table']==current['sha_table']
        assert run['state']=='solved' and not run['trace']['retimed'] and q['valid']=='True'
        with np.load(B/'evidence'/(tag+'.npz'),allow_pickle=False) as z:
            x=z['cm'][:,0]
            np.testing.assert_allclose(z['data'][:,0],np.arange(321)*.003,atol=1.e-8,rtol=0)
            np.testing.assert_allclose(x,z['data'][:,2]/z['data'][:,1]*1e3,atol=1.e-7,rtol=0)
        dat=np.genfromtxt(S/'traces'/(n+'.csv'),delimiter=',',names=True)
        a=x[80::40];b=dat['X_mm'][300::150]
        assert len(a)==len(b)==7
        np.testing.assert_allclose(np.diff(a)[-4:],json.loads(q['cycles']),atol=1.e-7,rtol=0)
        np.testing.assert_allclose(np.diff(b),current['dx'],atol=1.e-7,rtol=0)
        for i,(left,right) in enumerate(zip(a,b)):
            ends.append(dict(name=n,boundary=i,old_ms=240+i*120,now_ms=300+i*150,old_mm=left,now_mm=right))
        def measures(x,dt,f):
            return {f+'_first6_mm':x[-1]-x[0],f+'_six_speed_mm_s':(x[-1]-x[0])/(6*dt),
                    f+'_last4_mm':x[-1]-x[-5],f+'_last4_speed_mm_s':(x[-1]-x[-5])/(4*dt),
                    f+'_last4_positive':int((np.diff(x[-5:])>0).sum())}
        items.append(dict(name=n,old=tag,key=current['key'],material_table=run['table'],old_eligible=q['ok'],
           new_eligible=current['eligible'],**measures(a,.12,'old'),**measures(b,.15,'now')))
    assert len(items)==4
    csv_file(S/'reference'/'history.csv',items)
    csv_file(S/'reference'/'history_ends.csv',ends)
    for i in items:print(i['name'], {k:round(v,5) for k,v in i.items() if 'speed' in k or 'positive' in k})
if __name__=='__main__':compare()
