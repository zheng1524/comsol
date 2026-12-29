"""Synthetic time-axis cases. No physical scores or solver calls."""
from pathlib import Path
import sys
def test(root):
    if not __debug__:raise RuntimeError('use normal python')
    sys.path.append(str(root))
    from forward_window_017d import inspect_steps,strict_steps,NOTE
    head=['M17 START 0.001 1.200','Step Time Stepsize Res Jac Sol Order Tfail NLfail LinErr LinRes']
    step=[f'{k} {k/1000:.6f} .001 7 6 12 2 0 0 0 0' for k in range(1,1202)]
    exp=['M17 SOLVED 1']+[f'M17 {q} {k if q=="NODE" else k/1000} 0' for k in range(1201)
                             for q in ('DATA','MAG','NODE')]+['M17 DONE 1']
    def run(s=step,e=exp,h=head,n=1200):return inspect_steps(h+s+e,n)
    assert run(step[:-1])['ok'] and 'notice' not in run(step[:-1])
    assert run()['ok'] and run()['notice']==NOTE
    assert not strict_steps(head+step+exp)['ok'] and not run(step[:961],n=960)['ok']
    assert not run(step+['1202 1.202 .001 7 6 12 2 0 0 0 0'])['ok']
    assert not run(step[:-2])['ok'] and not run(step[:100]+step[101:])['ok']
    assert not run(step[:500]+step[499:])['ok']
    for k,s in [(550,'551 .55025 .00025 7 6 12 2 0 1 0 0'),
                (550,'551 .55025 .00025 7 6 12 2 0 0 0 0'),(1199,'1200 1.2001 .001 7 6 12 2 0 0 0 0'),
                (1200,'1201 1.201 .001 7 6 12 2 1 0 0 0'),(1200,'1201 1.201 .001 7 6 12 2 0 1 0 0')]:
        q=step.copy();q[k]=s
        assert not run(q)['ok']
    for e in [[],exp[:-1],exp[1:],exp[:-2]+exp[-1:],exp+[exp[-1]],exp[:-1]+[exp[1]]+exp[-1:]]:
        assert not run(e=e)['ok']
    for i,s in [(1,'M17 DATA 0.001 0'),(-4,'M17 DATA 1.201 0'),(-3,'M17 MAG nan 0'),
                (-2,'M17 NODE 1201 0'),(901,'M17 DATA 0.301 0'),(902,'M17 MAG 0.299 0')]:
        e=exp.copy();e[i]=s;assert not run(e=e)['ok']
    for h in [head[1:],['M17 START 0.001 1.201',head[1]],head+head,head[:1]]:
        assert not run(h=h)['ok']
    print('PASS: exact grid, optional trailing step, in-window retiming, malformed log, both counters, output edges, score start and legacy rejection.')
if __name__=='__main__':test(Path(sys.argv[1]).resolve() if len(sys.argv)>1 else Path.cwd())
