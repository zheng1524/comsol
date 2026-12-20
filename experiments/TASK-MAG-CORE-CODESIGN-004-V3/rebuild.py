"""No-solve regeneration of a model input, or a new single case in an empty future campaign."""
from native import *
from forward import forward
from search import project
import argparse
def cli():
    ap=argparse.ArgumentParser()
    ap.add_argument('mode',choices=['input','project','new-case'])
    ap.add_argument('source',type=Path,help='An immutable receipt or centers.json')
    args=ap.parse_args()
    src=read(args.source)
    with Exclusive():
        if args.mode=='project':
            tool,review,extra=project(src['routes'])
            if (OUT/'tooling.json').exists():assert hashobj(read(OUT/'tooling.json'))==hashobj(tool)
            put(LOC/'projection_rebuilt.json',tool);print(hashobj(tool));return
        data,info=prepare(src['spec'])
        if info['input_sha']!=src['input_sha']:raise RuntimeError('regenerated input mismatch')
        if args.mode=='input':
            d=LOC/'reconstructed'/src['attempt_id'];d.mkdir(exist_ok=True,parents=True)
            embed(d,data)
            print(d,info['input_sha'])
        else:
            if any(r['forward'] for r in entries()) or (OUT/'protocol.json').exists():raise RuntimeError('fresh project only')
            assert read(OUT/'offline.json')['passed']
            print(forward('REBUILD',src['spec'],1550)['state'])
if __name__=='__main__':cli()
