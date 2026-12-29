"""Offline destructive-path tests with monkeypatched subprocess, temporary files only."""
import tempfile,shutil
from pathlib import Path
from unittest.mock import patch
from types import SimpleNamespace
from screen_batch import freeze, run_one, next_case, locked, read, recheck, isolate, write, CODES, LOCAL
def fails(f,*args):
    try:f(*args)
    except (RuntimeError,FileExistsError,ValueError,AssertionError):return
    raise AssertionError('unexpectedly allowed')
def test(base):
    with tempfile.TemporaryDirectory() as tmp:
        loc=Path(tmp)
        for code in CODES:
            folder=loc/'prepared'/code;folder.mkdir(parents=True)
            for name in ('input.npz','mapping.json'):shutil.copyfile(base/code/name,folder/name)
        shutil.copyfile(base/'inputs.json',loc/'prepared/inputs.json')
        fakebin=loc/'bin/win64';fakebin.mkdir(parents=True)
        for name in ['comsolcompile.exe','comsolbatch.exe']:(fakebin/name).touch()
        freeze(loc,loc/'no-evidence')
        fails(freeze,loc,loc/'no-evidence')
        assert locked(loc)['newton']=='auto'
        calls=[]
        def fake(cmd,cwd,stdout,**kw):
            if cmd[0].endswith('compile.exe'):(cwd/'Robot17.class').touch()
            else:
                calls.append(cwd.name)
                stdout.write(b'M17 START 0.001 1.2\nStep Time Stepsize Res Jac Sol Order Tfail NLfail LinErr LinRes\n1 0.00025 0.00025 10 20 30 2 0 1 0 0\nM17 SOLVED 0\nM17 DONE 0\n')
            return SimpleNamespace(returncode=0)
        with patch('screen_batch.subprocess.run',side_effect=fake),patch('screen_batch.shutil.disk_usage',return_value=SimpleNamespace(free=8*1024**3)):
            fails(run_one,loc,'C0',loc);assert not calls
            fails(run_one,loc,'B0',loc)
            w=loc/'runs/B0'
            assert read(w/'status.json')['state']=='STOPPED' and read(w/'steps.json')['reason']=='retiming'
            fails(run_one,loc,'B0',loc);fails(run_one,loc,'C0',loc);fails(next_case,loc)
            fails(recheck,loc,'B0','test the one offline review')
            fails(recheck,loc,'B0','second review blocked')
            assert calls==['B0']
            isolate(loc,'B0','synthetic isolated issue')
            fails(run_one,loc,'B0',loc)
            assert next_case(loc)=='C0'
            fails(run_one,loc,'C0',loc);fails(isolate,loc,'C0','cannot release a second error')
            fails(run_one,loc,'D0',loc)
            assert calls==['B0','C0']
            (loc/'plan.json').write_text('{}')
            fails(locked,loc)
        print('PASS: mock only, one token per group, no resume after error, recheck once, stop on recurrence, freeze on tampering.')
if __name__=='__main__':test(LOCAL/'prepared')
