"""Windows host measurements. No host, user or license identifiers."""
from common import *
import ctypes as ct,struct,shutil,psutil,winreg
def topology():
    lib=ct.windll.kernel32
    size=ct.c_uint32()
    lib.GetSystemCpuSetInformation(None,0,ct.byref(size),None,0)
    buf=ct.create_string_buffer(size.value)
    assert lib.GetSystemCpuSetInformation(buf,size,ct.byref(size),None,0)
    allow=psutil.Process().cpu_affinity()
    k=0
    rows=[]
    while k<size.value:
        sz,tp,uid,group,thread,core,llc,numa,eff,flags=struct.unpack_from('<IIIH6B',buf,k)
        if tp==0:rows.append([group,thread,core,eff,bool(flags&1),thread in allow and not (flags&2 and not flags&4)])
        k+=sz
    return dict(physical=psutil.cpu_count(False),logical=psutil.cpu_count(),affinity=len(allow),
                available_cores=len({(r[0],r[2]) for r in rows if r[5]}),
                efficiency_classes=sorted({r[3] for r in rows}),parked=sum(r[4] for r in rows))
def resources(sec=.2):
    vm=psutil.virtual_memory()
    return dict(at=now(),cpu_pct=psutil.cpu_percent(sec),visible_gib=vm.total/2**30,free_gib=vm.available/2**30,
                disk_work_gib=shutil.disk_usage(ROOT).free/2**30,disk_system_gib=shutil.disk_usage('C:/').free/2**30,
                other_solvers=sum(p.info['name'].lower().startswith('comsolbatch') for p in psutil.process_iter(['name']) if p.info['name']))
def cpu():
    with winreg.OpenKey(winreg.HKEY_LOCAL_MACHINE,r'HARDWARE\DESCRIPTION\System\CentralProcessor\0') as k:
        return winreg.QueryValueEx(k,'ProcessorNameString')[0].strip()
def snapshot():
    kb=ct.c_ulonglong()
    assert ct.windll.kernel32.GetPhysicallyInstalledSystemMemory(ct.byref(kb))
    return dict(cpu=cpu(),installed_gib=kb.value/2**20,**topology(),**resources(2))
if __name__=='__main__':
    m=snapshot();print(m);put(OUT/'host.json',m)
