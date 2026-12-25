"""Dry work only. All charges, fake interruption and PID go to the ignored test folder."""
import account as a
from common import *
def check():
    base=a.LOC/'test';base.mkdir(exist_ok=True)
    a.LOC=base;a.L=base/'dummy.json';a.L.unlink(missing_ok=True)
    done=[]
    def deny(text,fun):
        try:fun()
        except RuntimeError as ex:
            assert text in str(ex);done.append(text)
        else:raise AssertionError(text)
    def empty(tag,kind='F'):
        with a.charge(tag,kind):pass
    def other():
        with a.exclusive():pass
    with a.exclusive():
        deny('already running',other)
        empty('D_stub');deny('already charged',lambda:empty('D_stub'))
        try:
            with a.charge('crash','R'):raise ValueError('artificial error')
        except ValueError:pass
        assert a.ledger()['items'][-1]['state']=='failure'
        done.append('failure charged')
        for k in range(3):empty('D_'+str(k))
        deny('budget exhausted',lambda:empty('D_4'))
        for k in range(4):empty('native_'+str(k),'COMSOL')
        deny('budget exhausted',lambda:empty('native_4','COMSOL'))
        b=a.ledger();b['items'][-1]['state']='reserved';a.settle(b)
    with a.exclusive():
        b=a.ledger()
        assert b['items'][-1]['state']=='interrupted' and b['COMSOL']==4 and b['F']==4 and b['R']==1
        done.append('interrupted retains cost')
        with a.charge('crash','R'):
            with a.charge('two','R'):
                try:empty('third','R')
                except AssertionError:done.append('third worker denied')
                else:raise AssertionError('bad concurrency')
        assert a.ledger()['R']==3 and a.ledger()['items'][-2]['state']=='done'
        done.append('recovery')
        a.PROTOCOL['max_cost']['R']=3
        deny('budget exhausted',lambda:empty('global','R'))
    put(OUT/'queue_test.json',dict(at=now(),tests=done,ok=True,real_charges=0))
if __name__=='__main__':check()
