"""Replay on a clean checkout with the 009 environment and COMSOL 6.1, or resume replay/."""
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import os,sys,subprocess,json
ROOT=Path(__file__).resolve().parent
OUT=ROOT/'replay'

def read(rel):
    return json.loads((OUT/rel).read_text(encoding='utf-8'))

def run(step):
    env=dict(os.environ,MAG010_OUT='replay',PYTHONUTF8='1')
    print('>>>',step,flush=True)
    subprocess.run([sys.executable,'-u',*step.split()],env=env,cwd=ROOT,check=True)

def crosscheck():
    for step in ('fem.py','batch.py check02','batch.py pair','compare.py',
                 'batch.py half','compare.py','solver_panels.py','animate.py'):
        run(step)
    results=read('comparison.json')
    if not all(results['checks'][t]['direction'] for t in ('U0_0','U0_3')) or results['gains']['COMSOL']<=0:
        raise RuntimeError('Check independent direction or improvement before any redesign')

def main():
    with ThreadPoolExecutor(1) as pool:
        solver=pool.submit(crosscheck)
        for step in ('phase.py','bearing.py','propose.py','test_pairs.py','halftime.py','gate.py','panels.py'):
            run(step)
        solver.result()
    if not read('gate.json')['phase_pass']:
        print('Phase preference not confirmed. No redesign.')
        return
    for step in ('search10.py','independent.py','attribution.py','dense.py','ledger.py','budget_panel.py','animate.py arms','verify.py'):
        run(step)
if __name__=='__main__':main()
