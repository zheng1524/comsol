"""A failure is recorded before handling. Only one documented correction can release the freeze."""
from common import *
class Halt(Exception):pass
class Gate:
    def __init__(self,path=OUT/'branches.json'):
        self.path=path
    def state(self):return read(self.path) if self.path.exists() else {}
    def info(self,branch):return self.state().get(branch,dict(status='READY',events=[],used=0))
    def guard(self,branch,retest=False):
        for b in dict.fromkeys(['ALL','F2',*(['OPT'] if branch in ('JOINT','CONTROL') else []),branch]):
            s=self.info(b)['status']
            if s in ('STOPPED','FROZEN','RETEST') and not(b==branch and retest and s=='RETEST'):raise Halt(b+' '+s)
    def event(self,b,s,**details):
        data=self.state();r=self.info(b)
        if r['status']=='STOPPED':raise Halt('persistent STOPPED '+b)
        if s=='RETEST':
            assert r['status']=='FROZEN' and not r['used'] and details.get('correction')
            r['used']=1
        if s=='RESTORED':assert r['status']=='RETEST' and r['used']==1
        r.update(status=s)
        r['events'].append(dict(at=now(),status=s,**details))
        data[b]=r;put(self.path,data)
    def freeze(self,b,label,reason,**evidence):
        self.event(b,'FROZEN',affected=label,reason=reason,**evidence)
    def stop(self,b,reason,**evidence):self.event(b,'STOPPED',reason=reason,**evidence)
    def amend(self,b,correction):self.event(b,'RETEST',correction=correction)
    def restored(self,b,label):self.event(b,'RESTORED',retest=label)
gates=Gate()
def stop_text(data):
    return [f"**{b} · {v['status']}** "+' → '.join(e.get('reason',e.get('correction',e['status'])) for e in v['events'])
          for b,v in data.items() if v['status'] in ('FROZEN','RETEST','STOPPED')]
