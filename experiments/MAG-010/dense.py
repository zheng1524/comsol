"""One matched pair only, only after a positive B advantage and final selection."""
from lab import *
from concurrent.futures import ThreadPoolExecutor
from search10 import guard,NOISE

def main():
    guard()
    rec=read(OUT/'selected.json')
    names=['U0','H12p']
    diff={n:rec['scores'][n+'B']-rec['scores'][n+'A'] for n in names}
    pick=max(diff,key=diff.get)
    output=OUT/'dense.json'
    if output.exists():
        assert read(output)['advantages']==diff
        return
    if diff[pick]<=NOISE:
        put(output,dict(advantages=diff,reason='no B advantage',pair=None))
        log('no B advantage',diff)
        return
    pair=[rec['best'][pick+k] for k in ('A','B')]
    def refine(t):
        if (OLD/'runs'/(t+'_dense.json')).exists():return read(path(t+'_dense'))
        return forward(t+'_dense',pick,flat(params(t)),level='dense')
    with ThreadPoolExecutor(2) as pool:
        a,b=pool.map(refine,pair)
    put(output,dict(advantages=diff,pair=pair,labels=[a['tag'],b['tag']],start=pick,
         scores=[a['J'],b['J']],advantage=b['J']-a['J'],valid=[a.get('valid',True),b.get('valid',True)]))
    log('selected pair',pair,a['J'],b['J'])
if __name__=='__main__':main()
