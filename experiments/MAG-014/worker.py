"""Windows queue. No dependency on an interactive console or web session."""
import traceback,subprocess,shutil
from controls import *
from diagnostics import dense
from comsol_pair import pair,PAIR
STATE=LOC/'status.json'
EVENT=OUT/'events.json'
STOP=LOC/'stop_after_stage'
def status(step,**kwargs):
    b=ledger()
    put(STATE,dict(pid=os.getpid(),at=now(),stage=step,budget={k:b[k] for k in ('F','R','COMSOL')},**kwargs))
    log('stage',step)
def plan():
    assert read(OUT/'queue_test.json')['ok']
    assert read(C/'score.json')['D'] and not read(C/'score.json')['target_gate']
    d=read(TEST/'D_decision.json');b=read(TEST/'B1_decision.json')
    ready=read(PAIR/'ready.json')['passed'] if (PAIR/'ready.json').exists() else False
    queue=[]
    if d['proceed']:queue+=['D_M0','D_perp','resolution']
    if b['selected']:queue+=['B2']
    if ready:queue+=['A_pair']
    return queue
def run(step):
    if step.startswith('D_'):
        if (TEST/(step+'.json')).exists():return
        if (PLAN/(step+'_skipped.json')).exists():return
        x=read(PLAN/(step+'.json')) if (PLAN/(step+'.json')).exists() else dmore(step[2:])
        if x:report_trial(step)
        else:log('skipped',step,'amplitude, norm or scalar leakage')
    elif step=='resolution':dense()
    elif step=='B2':bstep(read(TEST/'B1_decision.json')['selected'],2)
    elif step=='A_pair':log('pair',pair())
    else:raise ValueError(step)
def publish():
    status('publishing')
    cmd=[shutil.which('pwsh.exe') or 'pwsh.exe','-NoProfile','-File',str(ROOT/'publish.ps1'),'final']
    for attempt in range(2):
        code=subprocess.run(cmd,cwd=ROOT).returncode
        if not code:return read(LOC/'verified-final.json')['sha']
        if not attempt:time.sleep(20)
    raise RuntimeError('publication or remote readback failed')
def main(sync):
    with exclusive():
        todo=plan()
        evt=read(EVENT) if EVENT.exists() else dict(history=[],exceptions=[])
        def record_error(step,ex):
            traceback.print_exc()
            evt['exceptions'].append(dict(step=step,at=now(),error=str(ex)[:300]))
            put(EVENT,evt)
        for step in todo:
            if STOP.exists():status('paused',before=step);return
            status(step)
            before=now();outcome='checked'
            try:run(step)
            except Exception as ex:
                record_error(step,ex);outcome='exception'
            evt['history'].append(dict(step=step,start=before,end=now(),state=outcome))
            put(EVENT,evt)
        status('report')
        try:
            from report import report
            report(True)
        except Exception as ex:
            record_error('report',ex)
            b=ledger()
            prior=(ROOT/'README.md').read_text(encoding='utf8')
            write(ROOT/'README.md',f"# 收尾报告未通过全部核验\n\n本次累计 {b['F']}F、{b['R']}R、{b['COMSOL']} 个完整 COMSOL 名额。见 [运行异常](study/events.json) 和 [逐项预算](study/budget.json)。下方为先前的核验版本。\n\n"+prior)
        if sync:
            try:sha=publish()
            except Exception as exc:
                status('publish_failed',error=str(exc));raise
        else:sha=None
        status('complete',sha=sha,exceptions=evt['exceptions'])
if __name__=='__main__':
    if sys.argv[1:]==['check']:
        print('ready',plan(),'no work charged')
        assert shutil.which('pwsh.exe')
        s=Space(inputs(read(TEST/'B1_decision.json')['selected']),False) if read(TEST/'B1_decision.json')['selected'] else None
        if s:print('second parent',s.signature())
    elif sys.argv[1:] in (['resume'],['resume','publish']):main('publish' in sys.argv[2:])
    else:raise ValueError('check | resume [publish]')
