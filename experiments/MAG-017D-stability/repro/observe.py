"""Foreground review helper. One explicit group, no retries, no successor dispatch."""
import os, sys, time, datetime, json, re, subprocess, shutil
from pathlib import Path
import psutil
from screen_batch import LOCAL,ROOT,CODES,locked,next_case,read,write,check_inputs
from step_audit import inspect_steps
from stability import policy_id
def now():
    return datetime.datetime.now().astimezone().isoformat(timespec='seconds')
def run(c):
    assert __debug__ and c in CODES
    plan=locked(LOCAL)
    assert plan['cores']==8 and next_case(LOCAL)==c
    check_inputs(LOCAL)
    assert read(LOCAL/'policy.json')['id']==policy_id()
    free=psutil.virtual_memory().available/2**30
    assert len(psutil.Process().cpu_affinity())>=8 and psutil.cpu_count(logical=False)>=8 and free>1.2
    assert shutil.disk_usage(LOCAL).free>4*2**30
    assert not any((p.info['name'] or '').lower().startswith('comsolbatch') for p in psutil.process_iter(['name']))
    w=LOCAL/'runs'/c
    assert not w.exists()
    d=LOCAL/'monitor'/c
    d.mkdir(parents=True,exist_ok=False)
    t0=time.time()
    info=dict(code=c,started=now(),epoch=t0,free_gib=free,stage='LAUNCH',peak_mib=0.,peak_tree_mib=0.,cores=[],controller=os.getpid())
    cp=subprocess.Popen([sys.executable,'-B','-u','screen_batch.py','run',c],cwd=ROOT,creationflags=subprocess.CREATE_NO_WINDOW)
    root=psutil.Process(cp.pid)
    info['worker']=cp.pid
    table={};pids={};samples=[];last=0;header=[];offset=0;tail=b'';cycles=0
    while True:
        rc=cp.poll();ts=time.time()
        try:tree=root.children(recursive=True)+[root]
        except psutil.Error:tree=[]
        rss=0;batch=0;live=False
        for p in tree:
            try:
                name=p.name().lower()
                m=p.memory_info().rss/2**20
                rss+=m
                if name.startswith(('comsol','java')):
                    pids[p.pid]=name
                    if name.startswith('comsolbatch'):live=True
                    batch+=m
                    u=p.cpu_times()
                    table[p.pid]=u.user+u.system
            except psutil.Error:pass
        info['peak_tree_mib']=max(info['peak_tree_mib'],rss)
        if live:
            info.setdefault('batch_observed',ts)
            info['peak_mib']=max(info['peak_mib'],batch)
        if (w/'status.json').exists():
            info['stage']=read(w/'status.json')['state']
        if (w/'batch.log').exists():
            with (w/'batch.log').open('rb') as log:
                log.seek(offset)
                lines=(tail+log.read()).split(b'\n')
                offset=log.tell()
            tail=lines.pop()
            for line in lines:
                if len(line)>2048:continue
                l=line.decode('gb18030',errors='replace').strip()
                if l.startswith('M17 LICENSE '):info['module']=l.endswith('true')
                if l.startswith('M17 VERSION '):info['version_61']='6.1' in l
                if l.startswith('M17 START '):info['solver_started']=ts
                if l.startswith('M17 SOLVE_S '):info['solve_s']=float(l.split()[2])
                if l.startswith('M17 DONE '):info['done_marker']=True
                core=re.search(r'(\d+)\s*(?:个内核|cores?\b)',l)
                if core and int(core.group(1)) not in info['cores']:info['cores'].append(int(core.group(1)))
                if re.match(r'^(Step\b|步|时间步|\d+\s+[-+0-9.])',l,re.I) and len(l)<260:header.append(l)
        if ts-last>=8 or rc is not None or cycles<8:
            if header:
                st=inspect_steps(header)
                progress=st['evidence']['last']
                if progress:info.update(step=progress['step'],ms=progress['t_ms'])
                if st['first_retiming'] or st['first_nlfail'] or st['first_tfail']:
                    info.setdefault('alert',st['first_issue'])
            if info['cores'] and info['cores']!=[8]:info.setdefault('alert','cores')
            info.update(at=now(),elapsed_s=ts-t0,pids=pids,cpu_s=sum(table.values()))
            if info.get('step',0)>=30 and 'solver_started' in info:
                info['estimate_to_1200_s']=max(0,(ts-info['solver_started'])*(1200/info['step']-1))
            if rc is not None:info.update(exit_code=rc,finished=now(),exit_epoch=ts)
            write(d/'progress.json',info)
            with (d/'samples.csv').open('a',encoding='utf8') as f:
                print(ts,info['stage'],info.get('step',''),round(sum(table.values()),3),round(batch,2),round(rss,2),sep=',',file=f)
            last=ts
        if rc is not None:
            print('Finished',c,info['stage'],now(),flush=True)
            return rc
        cycles+=1
        time.sleep(2)
if __name__=='__main__':
    assert len(sys.argv)==2
    sys.exit(run(sys.argv[1]))
