"""Recheck the locked MAG-019 pilot from published data. No forward solves.
Pass --native to also verify the locally retained native files.
"""
import sys
from motion19 import (np,read,put,rows,sha,JOB,OUT,MET,INDEX,PLAN,OLD,trajectory,
                      motion,design,sh,hasharray,board,readout)
from validate19 import validate

HI=['H0','HA','HB']
BASE='W1'
def spec(n):
    return read(INDEX/(n+'.json'))['spec']
def plan(n):
    return read(PLAN/(n+'.json'))
def records():
    validate()
    m={f.stem:read(f) for f in sorted(MET.glob('*.json'))}
    assert len(m)==27 and all(v['solved'] and v['timing']['rc']==0 for v in m.values())
    d={(r['name'],r['window']):r for r in rows(OUT/'motion.csv')}
    counts={}
    for n,z in m.items():
        s=spec(n)
        if '--native' in sys.argv:
            meta=read(INDEX/(n+'.json'))
            for fn,ref in [('batch.log',z['timing']['log_sha']),('input.npz',meta['mesh_sha']),('Robot17.java',meta['java_sha'])]:
                assert sha(JOB/n/fn)==ref
        key=s['level']+str(s['driven'])
        counts[key]=counts.get(key,0)+1
        t,T,_=trajectory(n)
        assert s['end_ms']==(2+s['driven'])*T
        for window,i in [('full',0),('late',1 if s['driven']==2 else 2)]:
            observed=motion(t[i*T:],T)
            for k,v in observed.items():
                assert abs(float(d[n,window][k])-v)<1.e-7,(n,k)
            if i==0:
                assert abs(readout(board(n),observed['X'])['coverage']-float(d[n,window]['coverage']))<1.e-7
        if n in ('Mdiff','Mpair'):
            assert s['hashes']==spec(BASE)['hashes'] and s['rig']==spec(BASE)['rig']
            assert s['pose']['angles']!=spec(BASE)['pose']['angles']
        elif s['driven']>=4 and n!='W0':
            assert s['rig']==spec(BASE)['rig'] and s['pose']==spec(BASE)['pose']
    assert counts=={'H6':3,'L2':8,'L4':16}
    out=dict(completed=counts,retimed=sorted(n for n,z in m.items() if z['recovery']))
    return m,d,out

def geometry():
    fields={}
    for n in HI:
        _,a=design(plan(n))
        assert [hasharray(field) for field in a]==spec(n)['hashes']
        fields[n]=a
    out=[]
    for a,b in [('H0','HA'),('H0','HB'),('HA','HB')]:
        g=sh.movement(fields[a],fields[b])
        rms=np.array([v['rms']*1000 for v in g])
        out.append(dict(start=a,end=b,shell_core1_core2_um=rms,rms_um=np.sqrt(np.mean(rms**2)),
                        peak_um=1000*max(v['peak'] for v in g)))
    return out

def assess_model(d):
    s=read(OUT/'choices/slopes.json')
    J=np.array(s['J'])
    # Each row in D represents the positive test for one orthogonal mode.
    D=np.array([plan(f'G{i}p')['shape'] for i in range(4)])
    np.testing.assert_allclose(D@D.T,np.eye(4)*.72**2,atol=1.e-12)
    assert set(s['usable'])==set('G0p G0m G1p G2p G2m G3p'.split())
    def v(n):
        return np.array([float(d[n,'late'][k]) for k in ('forward','left','world_x','world_y')])
    ref=v(BASE)
    np.testing.assert_allclose(ref,s['at'][:4])
    direct=[]
    for j in range(4):
        p,m=f'G{j}p',f'G{j}m'
        np.testing.assert_allclose(D[j],-np.array(plan(m)['shape']))
        delta=(v(p)-v(m))/2 if m in s['usable'] else v(p)-ref
        np.testing.assert_allclose(J[:4]@D[j],delta,atol=1.e-8)
        direct.append(dict(mode=j,used=[n for n in (p,m) if n in s['usable']],derivative_times_step=delta,
            valid_pair_midpoint_offset=((v(p)+v(m))/2-ref) if m in s['usable'] else None))
    predictions=[]
    for r in read(OUT/'choices/proposals.json'):
        name=r['source'];q=np.array(plan(name)['shape']);a=np.linalg.solve(D.T,q)
        axis=1 if r['role']=='B' else 0
        total=(J@q)
        np.testing.assert_allclose(total,r['predicted_change'],atol=1.e-9)
        contributions=(D@J[axis])*a
        np.testing.assert_allclose(contributions.sum(),total[axis],atol=1.e-9)
        actual=v(name)-ref
        predictions.append(dict(name=name,axis=['forward','left'][axis],design_rms_um=r['overall_rms_um'],
            q_norm=np.linalg.norm(q),mode_coefficients=a,contribution_mm_per_cycle=contributions,
            single_sided_net=contributions[[1,3]].sum(),predicted=total[axis],observed=actual[axis],
            gain_ratio=actual[axis]/total[axis],predicted_Ex=s['at'][8]+total[8],
            predicted_roll_peak_deg=s['at'][6]+total[6]))
    return dict(mode_order=['G0p','G1p','G2p','G3p'],probe_norm=.72,fit=direct,steps=predictions)

def directions(d):
    out={}
    for label in ('full','late'):
        a=[]
        for n in HI:
            r=d[n,label]
            v=np.array([float(r[k]) for k in ['world_x','world_y','forward','left']]).reshape(2,2)
            a.append(np.rad2deg(np.arctan2(v[:,1],v[:,0])))
        diff=abs((a[1]-a[2]+180)%360-180)
        out[label]=dict(deg_world_body=dict(zip(HI,a)),separation_deg=diff)
    ver=read(OUT/'verdict.json')['separation']
    np.testing.assert_allclose(out['late']['separation_deg'],[ver['world_deg'],ver['body_deg']])
    return out

def summarize():
    m,d,out=records()
    out.update(geometry=geometry(),linear_fit=assess_model(d),directions=directions(d))
    out['high']={}
    for n,lo in zip(HI,('W1','TS','G1p')):
        t,T,z=trajectory(n)
        assert spec(n)['hashes']==spec(lo)['hashes']
        assert spec(n)['pose']==spec(lo)['pose']
        change=motion(t[:4*T+1],T)
        cycles=[motion(t[j*T:(j+1)*T+1],T) for j in range(6)]
        out['high'][n]=dict(low=lo,body_left_1_4_low=float(d[lo,'full']['left']),
                body_left_1_4_high=change['left'],x_1_4_change_vs_low=change['X']-float(d[lo,'full']['X']),
                body_left_per_cycle=[r['left'] for r in cycles],world_x_per_cycle=[r['X'] for r in cycles],
                body_forward_per_cycle=[r['forward'] for r in cycles],world_y_per_cycle=[r['Y'] for r in cycles],
                yaw_change=sum(r['yaw'] for r in cycles),peak=z['peak'],no_support_ms=z['flight_ms'])
    put(OUT/'review.json',out)
    return d,read(OUT/'review.json')
if __name__=='__main__':
    d,out=summarize()
    print('Validated',out['completed'],'native files' if '--native' in sys.argv else 'from archived traces')
    for z in out['geometry']:print(z)
    for s in out['linear_fit']['steps']:print(s['name'],s['predicted'],s['observed'],s['single_sided_net'])
