from forward import *
from search import checks
def precheck():
    library()
    offline=read(OUT/'offline.json')
    if not offline['passed']: raise RuntimeError('offline gate')
    pilots=[]
    for label,spec in checks().items():
        row=forward(label,spec,420 if label=='CTRL-P1' else 1150)
        pilots.append(row)
        if row['state']!='ok':
            raise RuntimeError('physics gate '+label+' '+row['state'])
        if label=='CTRL-P1':
            opened=[x for x in entries() if x['slot_id']=='READ-MPH']
            if opened:
                if opened[-1]['state']!='checked':raise RuntimeError('readback')
            elif not reopen(next((LOC/row['attempt_id']).glob('case*.mph'))):
                raise RuntimeError('MPH mismatch')
    return pilots
if __name__=='__main__':
    with Exclusive():precheck()
