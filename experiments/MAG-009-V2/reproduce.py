"""Full replay, isolated from the committed evidence. See METHOD.md."""
import os,sys,subprocess
from pathlib import Path

if __name__=='__main__':
    root=Path(__file__).resolve().parent
    env=dict(os.environ,PYTHONUTF8='1',OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',MAG009_OUT='replay')
    commands=['implicit_reference','audit_shapes','capacity','short_probe','trials',
              'directions','optimize','regularization','solid_audit','contact_audit',
              'post','report','figures','motion','verify']
    for script in commands:
        print('>>>',script,flush=True)
        subprocess.run([sys.executable,'-u',script+'.py'],env=env,cwd=root,check=True)
