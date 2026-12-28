from gate import *
from trust import *
import tempfile
def test():
    c=np.array([.010,.006,.002,.016,.002])
    tests=[]
    for d in [1.,.5]:
        a=allocate(c,d)
        actual=a*np.array([T['rms']]*3+[-T['deg'],T['deg']])
        np.testing.assert_allclose(actual,np.array([.005,.003,.001,-.16,.02])*d)
        np.testing.assert_allclose([np.linalg.norm(a),c@a],[d,d*.020])
        tests.append(dict(delta=d,coeff=a,plan=actual,gain=c@a))
    assert not allocate([0]*5,1.).any()
    q=radius(.018,.005,.003,.99,1.,True,False)
    assert q['accepted'] and q['next_delta']==.5
    for rho,crit,r,ok,nxt in [(.09,0,1,False,.5),(.1,0,1,True,.5),(.4,0,1,True,1),(.75,0,1,True,1),(.85,0,.79,True,1),(.9,1,1,True,1),(.8,0,1,True,1.5),(-.5,0,1,False,None)]:
        ans=radius(1.,rho,.003,r,1.,True,crit)
        assert ans['accepted']==ok and ans['next_delta']==nxt
    with tempfile.TemporaryDirectory(dir=LOC) as t:
        path=Path(t)/'mock.json';g=Gate(path)
        sent=[];blocked=[]
        def send(b,retest=False):
            try:Gate(path).guard(b,retest)
            except Halt:blocked.append(b);return
            sent.append(b)
        send('P22');g.freeze('P22','first','模拟缩步');send('P22')
        g.amend('P22','模拟修正牛顿迭代上限');send('P22',True)
        g.freeze('P22','second','模拟复验失败');g.stop('P22','复验仍缩步，取消余项')
        send('P22');send('P22',True);send('F4')
        assert sent==['P22','P22','F4'] and blocked==['P22']*3
        brief=stop_text(Gate(path).state())
        assert len(brief)==1 and 'STOPPED' in brief[0]
        g.stop('OPT','模拟伴随失败');send('JOINT');send('F8')
        assert blocked[-1]=='JOINT' and sent[-1]=='F8'
        g.stop('F2','模拟基线失效');send('F8');assert blocked[-1]=='F8'
        return dict(mock=True,solver_starts=0,at=now(),tests=tests,accept_shrink=q,sent=sent,blocked=blocked,brief=brief,restart_denied=True)
if __name__=='__main__':
    r=test();print(r);put(OUT/'dry_test.json',r)
