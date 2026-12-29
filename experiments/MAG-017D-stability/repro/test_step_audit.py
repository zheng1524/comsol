"""Offline synthetic tests, no COMSOL process and no measured data."""
from step_audit import inspect_steps
import json
HEAD='Step Time Stepsize Res Jac Sol Order Tfail NLfail LinErr LinRes'
ZH='步 时间 步长 残差 雅可比 解 阶数 时间步失败 非线性失败 线性误差 线性残差'
def steps(n,head=HEAD):
    yield head
    yield '0 0 -out 1 1 1 0 1e-12 1e-12'
    for i in range(1,n+1):
        out=' out' if i%3==0 else ''
        yield f'{i} {i/1000:.6f} .001{out} 10 3 9 2 0 0 9e-10 1e-18'

def run():
    seq=list(steps(1200))
    assert inspect_steps(seq)['ok']
    old=list(steps(960,ZH))
    assert inspect_steps(old,960)['ok']
    alt=list(steps(3,'Step Time [s] Step size Res Jac Sol LinIt Order NLFail TFail LinErr LinRes'))
    alt[2:]=[s.replace('10 3 9 2','10 3 9 11 2').replace(' out','out') for s in alt[2:]]
    assert inspect_steps(alt,3)['ok']
    alt[3]=alt[3].replace('11 2 0 0','11 2 0 1')
    alt[4]=alt[4].replace('11 2 0 0','11 2 1 1')
    r=inspect_steps(alt,3)
    assert r['first_tfail']['step']==2 and r['first_nlfail']['step']==3 and not r['ok']
    # Model the known shape of the 017C failure, without claiming actual header evidence.
    ja=list(steps(550))
    for i in range(551,962):
        ja.append(f'{i} {(i-.75)/1000:.8f} {".00025" if i==551 else ".001"} 12 11 10 2 0 1 0 0')
    r=inspect_steps(ja,960)
    assert r['reason']=='retiming' and r['first_issue']['step']==551 and r['first_nlfail']['dt_ms']==.25
    assert r['first_tfail'] is None and r['evidence']['records']==961 and r['evidence']['last']['t_ms']==960.25
    for bad in (seq[1:],seq[:-1],seq[:10]+seq[11:],seq[:10]+seq[9:],seq+[seq[-1]],
                [HEAD.replace('Tfail','??')]+seq[1:],seq[:4]+['Step Time Badheader']+seq[4:],
                seq[:9]+['8 0.008 NaN 0 0 0 2 0 0 0 0']+seq[10:]):
        r=inspect_steps(bad)
        assert not r['ok'] and r['needs_offline_review'] and r['first_nlfail'] is None,r
        json.dumps(r,allow_nan=False)
    last=seq[:-1]+[seq[-1].replace('1.200000','1.200250')]
    assert inspect_steps(last)['reason']=='retiming'
    assert inspect_steps([HEAD]+seq[2:6]+[HEAD]+seq[6:])['ok']
    assert inspect_steps(['M17 START 0.001 1.20']+seq+['M17 SOLVED 200.0'])['ok']
    assert not inspect_steps(['M17 START 0.001 1.2']+seq+['M17 START 0.001 1.2']+seq)['ok']
    r=inspect_steps(seq[:-1]+[seq[-1].replace('9 2 0 0','9 2 0 1')])
    assert r['reason']=='nonlinear_failure' and not r['ok']
    print('PASS: 1200/960 x 1 ms, English and Chinese headers, out markers, optional columns, repeated headers, missing/duplicate/unclear records, separate Tfail/NLfail, 0.25 ms event, endpoint drift. Synthetic logs only.')
if __name__=='__main__':run()
