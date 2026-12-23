"""Evidence for the two compulsory first steps when there is no acceptable 8T baseline.
These designs cannot be accepted or chained. No angle changes and no selection on score.
"""
from propose import *
def targets():
    assert not read(OUT/'qualified.json')['selected']
    names=[r['tag'] for r in read(OUT/'representatives.json').values() if r['tag']]
    return [t for t in names if result(t)['J'] is not None and result(t)['checks']['finite']][:2]
def make(t):
    return plan(t,t+'_diag',1,mode='diagnostic')
if __name__=='__main__':
    assert not ORIGINAL and not EXPLICIT
    trials=parallel(make,targets(),2)
    if 'forward' in sys.argv:
        for r in parallel(evaluate,trials,2):
            assert not r['accepted']
