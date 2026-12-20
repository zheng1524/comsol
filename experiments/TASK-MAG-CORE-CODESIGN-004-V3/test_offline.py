import itertools
from geometry import *
from mesh import integrate,build
from search import *
from native import put,OUT,whitelist,prepare,admit,recoverable,hashobj

def require_error(fn):
    try: fn()
    except (RuntimeError,ValueError): return
    raise AssertionError('accepted invalid input')
def material():
    def stress(F,L,mu,k,eta):
        J=np.linalg.det(F);cof=J*np.linalg.inv(F.T)
        return mu*J**(-2/3)*(F-(np.sum(F**2)+1)*cof/(3*J))+k*(J-1)*cof+eta*(L+L.T)@cof
    for E,nu in [(42700,.49),(163000,.49),(12000000,.30)]:
        p=[E/(2+2*nu),E/(3-6*nu),.8]
        R=np.array([[0.,-1.],[1.,0.]])
        assert np.max(abs(stress(np.eye(2),R,*p)))<1e-11
        assert np.max(abs(stress(R,R,*p)))<1e-11
        F=np.array([[.95,.2],[-.1,1.1]])
        assert np.allclose(stress(R@F,R@F@R.T+R,*p),R@stress(F,F,*p))
    assert abs(96e-9*M*1e-4-5.9424e-7)<1e-15
def tests():
    assert abs(MEAN-.125)<1e-14 and abs(DEN-.875)<1e-14
    assert np.isclose(bw@q(bx),0) and np.allclose(q(bx),q(24-bx))
    assert abs(16*.92*18/96-2.76)<1e-12 and abs(16*1.08-17.28)<1e-12
    assert abs(max(abs(q(bx))))<=1
    material()
    x=[4,11.5,19.5];y=[4.3,4.5,4.25]; V=[27,39,30]; L=[4.5,6.5,5.]
    g=gaps(x,L)
    v=inverse(np.array(V0[3])-18,np.array(V)-18)
    p=inverse(G0[3]-min_g(3),g-min_g(3))
    c=dict(b=np.r_[np.zeros(5),p,(np.array(y)-4.35)/.3,v].tolist(),n=[2,8,22])
    d=design(c)
    for key,target in zip(['x','y','V','L','gaps'],[x,y,V,L,[1.75,2,2.25,2]]):
        assert np.allclose(d[key],target)
    assert abs(inspect(d)['cover']-.65)<1e-10
    result=dict(interface=dict(center=c,physical=d,mesh=prepare(job(d))[1]),ranks={},extremes=[],B={})
    assert abs(round(np.linalg.det(np.array(CFG['A'][2]))))==1
    assert len(set(tuple(a*a[0]) for a in G.T))==13
    assert shift(zero(1),'A1',-1)['n']==[23] and shift(dict(zero(1),n=[23]),'A1',1)['n']==[0]
    for k in KS:
        d=baseline(k)
        assert np.allclose(d['x'],X0[k]) and np.allclose(d['y'],4.35) and np.allclose(d['V'],V0[k])
        assert np.allclose(d['gaps'],G0[k])
        assert abs(reference(d)['ratio']-1)<1e-10
        if k>1: assert reference(baseline(k,True))['ratio']<1e-12
        for mode in ('P' if k==1 else 'PA'):
            s=job(baseline(k,mode=='A'))
            result['B'][f'B{k}-{mode}']=dict(**prepare(s)[1],physical=s['design'],stats=reference(s['design']))
        assert inspect(d)['cover']>=.64999
        assert abs(inspect(d)['distances']['2-4'][0]-.7)<1e-9
        assert abs(inspect(d)['distances']['4-Z'][0]-.75)<1e-9
        for i in range(k):
            n=[0]*k;n[i]=12
            e=design(dict(zero(k),n=n))
            whitelist(job(e),job(d))
            a=vectors(e);a[i]*=-1
            assert np.allclose(vectors(d),a)
            assert prepare(job(e))[1]['mesh']['mg']==prepare(job(d))[1]['mesh']['mg']
            n[i]=24
            assert prepare(job(design(dict(zero(k),n=n))))[0]==prepare(job(d))[0]
        def response(i,eps):
            b=np.zeros(4+3*k); b[i]=eps
            return design(dict(zero(k),b=b))
        a=np.array([[(np.array(response(i,1e-5)[key])-response(i,-1e-5)[key])/2e-5
                    for key in ('V','x','y')] for i in range(5,4+3*k)])
        rv=int(np.linalg.matrix_rank(a[:,0],tol=1e-7))
        rp=int(np.linalg.matrix_rank(a[:2*k,1:].reshape(2*k,-1),tol=1e-7))
        assert (rv,rp)==(k-1,2*k)
        result['ranks'][str(k)]=[rv,rp]
        for i,j in itertools.product(range(4+3*k),(-1,1)):
            try: status=prepare(job(response(i,j)))[1]['cover']
            except ValueError as e:status=str(e)
            result['extremes'].append([k,i,j,status])
        require_error(lambda:whitelist(job(response(0,.05)),job(d)))
    C=list(map(zero,KS))
    for label in CFG['full']:
        c,probes,history=pair(C,label)
        assert len(probes)==6,(label,history)
        result[label]=[c,history]
    assert update(C,'A1',5,{'K1p':1},1e-5,None)[0]==C
    assert not enough([],['G1','G2','G3','A1','A2'])
    assert update(C,'A1',5,{f'K{k}{s}':(-1 if s=='p' else 0.) for s in 'pm' for k in KS},1e-5,None)[0][0]['n']==[19]
    for label in ('G1','A1'):
        c=radius(label)
        mock={f'K{k}{s}':(.053 if s=='p' else -.03) for s in 'pm' for k in KS}
        after,info=update(C,label,c,mock,1e-5,'G2')
        assert all(a!=b for a,b in zip(after,C))
        assert after==update(C,label,c,mock,1e-5,'G2')[0]
        assert update(C,label,c,dict(mock,K3p=None),1e-5,'G2')[0]==C
    tooling,nom,extra=project(C)
    assert tooling['N']==160 and len(nom)==14 and len(extra)==28
    for j in KS:
        assert np.allclose(nom[f'O-K{j}']['design']['V'],V0[j])
    assert np.allclose(snap([1.05,2.15],.1),[1.,2.1])
    assert list(counts(160,[48.3,47.7]))==[80,80]
    rec=dict(forward=True,reserve=120,slot_id='T',attempt_id='001-T',state='started',input_sha='xx')
    require_error(lambda:admit([rec]*100,30,True))
    require_error(lambda:admit([rec],35900,True))
    assert not recoverable([rec],'T','xx')
    rec['state']='interrupted'
    assert recoverable([rec],'T','xx') and not recoverable([rec],'T','xy')
    assert not recoverable([rec,dict(rec,recovery=True)],'T','xx')
    result.update(full=directions(CFG['full']),short=directions(CFG['short']),passed=True)
    return result
if __name__=='__main__':
    r=tests()
    put(OUT/'offline.json',r)
    print('PASS',r['ranks'],'extremes',len(r['extremes']),'rejects',[t for t in r['extremes'] if isinstance(t[-1],str)])
