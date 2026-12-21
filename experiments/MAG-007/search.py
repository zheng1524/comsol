"""Paired perturbations in dimensional blocks; no surrogate scores."""
import numpy as np
from geometry import BLOCKS, SCALE, C, decode, OUT, read, save

def direction(k):
    r = np.random.default_rng([C["seed"],k,7])
    signs = r.choice([-1.,1.],len(SCALE))
    d = SCALE*signs
    for b in BLOCKS.values():
        d[b] /= np.sqrt(len(b))
    return d / k**.101

def backtrack(z,d,sides):
    shrink = 1.
    log = []
    for _ in range(22):
        try:
            for s in sides:
                decode(z+s*shrink*d)
            return shrink,log
        except ValueError as exc:
            log.append(str(exc))
            shrink *= .5
    return 0.,log

def feasible_trial(k,z,r):
    # No call to the dynamics here. Each block tries new random directions
    # locally before shrinking. Never compensate an infeasible core by
    # redrawing the shell. Each accepted increment is geometrically feasible.
    u = z.copy()
    log = {}
    for group in r.permutation(list(BLOCKS)):
        ix = BLOCKS[group]
        radius = .80*(2/k)**.20 if k<=8 else .19*(.87**(k-9))
        for j in range(96):
            scale = radius*.5**(j//12)
            trial = u.copy()
            trial[ix] += scale*SCALE[ix]*r.uniform(-1.,1.,len(ix))
            try:
                decode(trial)
                u = trial
                log[str(group)] = [j+1,scale]
                break
            except ValueError:
                continue
        else:
            log[str(group)] = [96,0.]
    return u,log

def proposal(k,z,env,inc):
    d = direction(k)
    scale,why = backtrack(z,d,[1,-1])
    if k>=2:
        gen = np.random.default_rng([C["seed"],k,7,ord(env)])
        origin = z if k<=8 else np.array(inc["z"])
        a,t1 = feasible_trial(k,origin,gen)
        b,t2 = feasible_trial(k,origin,gen)
        return dict(k=k,env=env,z=z,raw=d,scale=scale,why=why,method="分块双提案" if k<=8 else "局部双提案",
                    trials=[t1,t2],plus=a,minus=b)
    assert scale>0
    return dict(k=k,env=env,z=z,raw=d,scale=scale,why=why,method="SPSA",
                plus=z+d*scale,minus=z-d*scale)

def changes(g,h):
    a,b = g["arms"],h["arms"]
    d = np.vstack([u-v for u,v in zip(b,a)])
    return dict(dcore=h["cmag"]-g["cmag"],dv=h["volumes"]-g["volumes"],
                dbay=h["bay"]-g["bay"],belly_max=np.max(abs(d[:,1])),
                belly_rms=np.linalg.norm(d[:,1])/len(d)**.5,top_max=max(abs(d[:,2])),
                width_max=max(abs(d[:,3])),dx=max(abs(d[:,0])))

def update(p,runs,incumbent):
    z = p["z"]
    k = p["k"]
    a,b = runs
    # In scaled coordinates the two-point estimate in block B is
    # proportional to (S+ - S-) * sqrt(n_B) * signs. Normalize each block,
    # then limit the center move to a fraction of this feasible probe.
    best = max((r for r in [incumbent,a,b] if not r["status"]),key=lambda r:r["S"],default=incumbent)
    if a["status"] or b["status"]:
        sign = int(not a["status"])-int(not b["status"])
    else:
        sign = np.sign(a["S"]-b["S"])
    step = .79/k**.14
    znext = z+sign*step*(p["plus"]-p["minus"])/2
    if k>=2:
        # Center between measured elite and this round's measured leader.
        # If a proposal is a record, approach it from the old center.
        leader = max((r for r in runs if not r["status"]),key=lambda r:r["S"],default=best)
        new_record = best["tag"]!=incumbent["tag"]
        anchor = z if new_record else np.array(best["z"])
        if k>8:
            anchor = np.array(incumbent["z"])
        step = .86 if new_record else .30
        move = (np.array(leader["z"])-anchor)*step
        step *= backtrack(anchor,move,[1])[0]
        znext = anchor+(np.array(leader["z"])-anchor)*step
    change = changes(decode(z),decode(znext))
    return dict(**p,tags=[a["tag"],b["tag"]],scores=[a["S"],b["S"]],winner=best["tag"],
                sign=sign,step=step,after=znext,change=change,
                proposals=[changes(decode(z),decode(p[j])) for j in ["plus","minus"]])

def plan(k):
    init = read(OUT/"preflight.json")
    jobs,plans = [],[]
    for env in C["mu"]:
        prev = read(OUT/"rounds"/f"{env}{k-1:02}.json") if k>1 else None
        z = np.array(prev["after"] if prev else init["z"])
        inc = read(OUT/"runs"/((prev["winner"] if prev else "U0_"+env)+".json"))
        p = proposal(k,z,env,inc)
        plans.append((p,inc))
        jobs.extend([(f"{env}{k:02}p",env,p["plus"]),(f"{env}{k:02}m",env,p["minus"])])
    return jobs,plans

def finish(k,jobs,plans,runs,secs):
    for j,(p,inc) in enumerate(plans):
        record = update(p,[runs[job[0]] for job in jobs[2*j:2*j+2]],inc)
        print(k,p["env"],p["method"],p["scale"],record["winner"],record["change"],flush=True)
        save(OUT/"rounds"/f"{p['env']}{k:02}.json",record)
    save(OUT/"timing"/f"round{k:02}.json",dict(batch_s=secs))
