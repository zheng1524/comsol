"""Run isolated bookkeeping tests. Only the real, completed 90 ms impact is used for the cache test."""
from unittest.mock import patch
import tempfile
import native as n
from common import *
def blocked(exc,fn):
    try:fn()
    except exc:return True
    raise AssertionError('unexpectedly allowed')
def exercise():
    result={}
    with tempfile.TemporaryDirectory(dir=LOC) as tmp:
        home=Path(tmp)
        with patch.object(n,'BOOK',home/'mock.json'),patch.object(n,'LOC',home):
            with n.exclusive():
                def nested():
                    with n.exclusive():pass
                result['lock']=blocked(RuntimeError,nested)
                n.reserve('a','x','full','test')
                result['duplicate']=blocked(AssertionError,lambda:n.reserve('a','x','full','test'))
                n.reserve('b','x','full','test')
                result['parallel_limit']=blocked(AssertionError,lambda:n.reserve('c','x','full','test'))
                n.settle('a','failed');n.settle('b','solved')
                for i in range(10):
                    n.reserve(str(i),'x','full','test');n.settle(str(i),'solved')
                result['failed_charged']=blocked(n.Budget,lambda:n.reserve('too_many','x','full','test'))
                for i in range(3):
                    n.reserve('s'+str(i),'x','short','test');n.settle('s'+str(i),'solved')
                result['short_cap']=blocked(n.Budget,lambda:n.reserve('s4','x','short','test'))
                b=n.ledger();b.update(items=[],epoch=time.time()-P['deadline_s']+15);put(n.BOOK,b)
                result['forecast_stop']=blocked(n.Budget,lambda:n.reserve('late','x','full','test'))
                b.update(epoch=time.time()-P['deadline_s']-1);put(n.BOOK,b)
                result['deadline']=blocked(n.Budget,n.clock_guard)
                before=n.ledger()
                with patch.object(n,'call',side_effect=AssertionError('unexpected native process')):
                    r=n.solve('impact',read(OUT/'selection.json')['selected'],.09)
                result['skip_completed']=r['state']=='solved' and n.ledger()==before
    assert all(result.values());return result
P=n.P
if __name__=='__main__':print(exercise())
