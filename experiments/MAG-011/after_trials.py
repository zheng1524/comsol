"""Continue only when both isolated trials have closed their accounting records."""
from common import *
from audit import main
from comparison import export

def post():
    if not all((OUT/'decisions'/(t+'_diag.json')).exists() for t in ['K2_017','K3_033']):
        raise RuntimeError('Missing trial or producer still active. Look at diagnostics.err')
    if any(i['state']=='reserved' for i in read(BASE/'budget.json')['items']):
        raise RuntimeError('An outstanding reservation exists. Check the running worker first.')
    main()
    export()
    log('diagnostic comparison written')

if __name__=='__main__':
    if 'wait' in sys.argv:
        for i in range(360):
            if all((OUT/'decisions'/(t+'_diag.json')).exists() for t in ['K2_017','K3_033']):break
            if i%15==0:log('waiting for the two isolated re-evaluations')
            time.sleep(2)
    post()
